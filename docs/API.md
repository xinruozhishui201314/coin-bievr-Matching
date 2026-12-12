# API

Two front ends share one engine (`bievr::align`, see
[PRINCIPLE.md](PRINCIPLE.md)):

| header | namespace | dependency |
|---|---|---|
| `pcl/bievr_registration.h` | `pcl::BIEVRRegistration<PointSource, PointTarget, Scalar>` | PCL (>= 1.10, tested with 1.14) |
| `pcl_bievr/bievr_api.h` | `bievr::Registration` | Eigen only |

Both follow the `pcl::Registration` protocol: feed source and target, call
`align()`, read the final transformation. Neither needs an IMU and neither
de-distorts: the clouds must already be de-distorted, in metres, in the sensor
frame of their own capture (the target may be an accumulated submap expressed in
the target keyframe's frame).

## PCL front end

```cpp
#include <pcl/bievr_registration.h>

pcl::PointCloud<pcl::PointXYZI>::Ptr query = ...;   // de-distorted keyframe
pcl::PointCloud<pcl::PointXYZI>::Ptr submap = ...;  // accumulated map (>= 3 scans)

pcl::BIEVRRegistration<pcl::PointXYZI, pcl::PointXYZI> reg;
reg.setInputSource(query);
reg.setInputTarget(submap);
reg.setInputVoxelSize(0.5);        // finest level, pixel = 0.05 m
reg.setNumPyramidLevels(3);        // 2.0 / 1.0 / 0.5 m
reg.setUseIntensity(true);         // ignored for point types without .intensity
reg.setMaxCorrespondenceDistance(1.5);   // optional hard gate [m]

pcl::PointCloud<pcl::PointXYZI> aligned;
reg.align(aligned);                       // or reg.align(aligned, prior.cast<float>())
Eigen::Matrix4f T = reg.getFinalTransformation();

// valid      : density / convergence gates passed
// numWeak==0 : no weakly observable direction in the normal equations
// costRatio  : < 0.9 means the finest level actually refined the coarse result
if (reg.isAlignmentValid() && reg.getNumWeakDirections() == 0 &&
    reg.getCostRatio() < 0.9) {
  addLoopClosure(T, reg.getFitnessScore(1.0), reg.getCorrespondenceRatio());
}
```

`getFitnessScore(double max_range)` is implemented with the BIEVR KD-tree, so
the PCL `search`/`kdtree` modules are not required. `setIndices` (source subset)
works as usual.

## Eigen front end

```cpp
#include "pcl_bievr/bievr_api.h"

bievr::Matrix3X target_points;                  // 3 x N
std::vector<double> target_intensity;           // one per point, < 0 = unknown
bievr::Registration reg;
reg.setInputTarget(target_points, &target_intensity);   // not copied
reg.setInputSource(source_points, &source_intensity);
reg.setInputVoxelSize(0.5);
if (reg.align(initial_guess)) {
  const Eigen::Isometry3d T_target_source = reg.getFinalTransformation();
}
```

One-shot: `bievr::align(target, &t_int, source, &s_int, guess, config)` returns a
`bievr::PipelineResult` with the pose, all diagnostics and per-level reports.

## Loop closure without a prior

```cpp
reg.setSearchInitialGuess(/*on=*/true,
                          /*translation_range=*/4.0,   // +-4 m in x/y/z
                          /*yaw_range_deg=*/20.0,      // +-20 deg
                          /*translation_steps=*/3,     // 3 samples per axis
                          /*yaw_steps=*/9,             // 9 yaw samples
                          /*max_hypotheses=*/2);       // refine the best 2
```

The hypotheses are scored on the coarsest level with a 1500 point subsample and
ranked by mean robust cost; the winners are refined through the whole pyramid.
Cost: ~1-1.6 s for 243 hypotheses + 2 refinements on a 600 k point submap,
against ~0.5-0.7 s for a plain alignment. `getResult().hypothesis_costs` exposes
the ranking, and `best_hypothesis` indexes it.

Recommended grid: the spacing must be smaller than the convergence basin of the
coarse level (about 2 x the coarsest voxel for well structured scenes). For a
park-like scene use `translation_steps = 5` over a smaller range, or seed the
guess from place recognition.

## Configuration

`bievr::PipelineConfig` (and the matching setters of both front ends):

| field | default | meaning |
|---|---|---|
| `voxel_size` | 0.25 | finest voxel edge [m] |
| `pixel_size` | 0.025 | finest image pixel [m] (COIN-BIEVR: voxel/10) |
| `num_levels` | 4 | pyramid levels (0.25 / 0.5 / 1.0 / 2.0 m) |
| `correspondence_cascade` | 1 | maps per point in the correspondence search (1 = finest only, 0 = same as 1). >1 lifts the coverage but biases the estimate; clamped to basin levels |
| `level_scale` | 2.0 | coarse voxel = voxel * scale^level |
| `coarsest_voxel_limit` | 0 (auto) | levels coarser than this are dropped |
| `min_points_per_voxel` | 4 | BIEVR's `kNMinValid` |
| `use_planarity_check` | true | reject non planarity patches |
| `planarity_threshold` | 0.15 | `lambda0 < 0.15 lambda1` |
| `min_inplane_ratio` | 0.02 | `lambda1 > 0.02 lambda2` (rejects lines) |
| `source_leaf_scale` | 0.5 | source thinning leaf = voxel * this |
| `max_source_points` | 30000 | cap per level |
| `use_intensity` | true | photometric term (needs intensity on both clouds) |
| `intensity_weight` | 0.0015 | COIN-BIEVR's weight for [0,255] intensities |
| `normalize_intensity` | true | robust 5-95 % rescaling to [0,255] |
| `intensity_max_range` | 0 | restrict the photometric term to close points |
| `intensity_max_level` | 1 | coarsest level that still uses intensity |
| `loss` | Geman-McClure | or `LossType::kHuber` (upstream) |
| `loss_delta` | 0.1 | robust threshold at the finest level [m]; scales with the voxel size |
| `max_iterations` | 30 | per level and hypothesis |
| `max_correspondence_distance` | 0.5 | hard height-residual gate [m] in the correspondence search, 0 = off |
| `use_degeneracy_projection` | true | freeze unobservable directions |
| `degeneracy_eigen_ratio` | 1e-4 | scaled eigenvalue ratio below which a direction is frozen |
| `weak_degeneracy_ratio` | 1e-2 | ratio used for the "weak" report |
| `min_correspondence_ratio` | 0.05 | validity threshold on the correspondence ratio |
| `min_correspondence_count` | 200 | validity threshold on the absolute number of correspondences (OR-ed with the ratio) |
| `compute_fitness_metrics` | true | build the metric KD-tree |
| `inlier_threshold` | 0.2 | inlier distance for `inlier_ratio` [m] |

## Building

```bash
cmake -S . -B build -DBIEVR_BUILD_TESTS=ON -DBIEVR_BUILD_PCL=ON
cmake --build build -j
ctest --test-dir build --output-on-failure     # or ./build/test_bievr
./build/benchmark                              # the tables in REVIEW.md
```

`BIEVR_BUILD_PCL=ON` compiles the PCL adapter (adds `pcl::registration` as a
dependency); the core library and `bievr::Registration` only need Eigen.
