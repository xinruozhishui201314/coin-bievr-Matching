# BIEVR registration (PCL-style, IMU-free)

A standalone, PCL-style point-cloud registration module built on the **BIEVR**
(oriented bump-image / voxel-plane) residual model of ETH Zurich's
[COIN-BIEVR](https://github.com/ethz-asl/COIN-BIEVR), extended with a
multi-resolution solver, a loop-closure initialisation search and degeneracy
analysis.

It is meant for **scan-to-map / scan-to-submap matching in a SLAM back end**
(loop closure, map refinement, relocalisation) and drops into both PCL and
non-PCL code bases:

```cpp
// PCL interface, exactly like pcl::IterativeClosestPoint / pcl::NDT / pcl::GICP
pcl::BIEVRRegistration<pcl::PointXYZI, pcl::PointXYZI> reg;
reg.setInputSource(query);
reg.setInputTarget(submap);
reg.setInputVoxelSize(0.5);
reg.setUseIntensity(true);          // photometric term, COIN's addition to BIEVR
reg.align(aligned);
Eigen::Matrix4f T_target_source = reg.getFinalTransformation();
```

```cpp
// the same engine without PCL (Eigen only)
bievr::Registration reg;
reg.setInputTarget(target_points, &target_intensity);
reg.setInputSource(source_points, &source_intensity);
reg.align(prior);                   // Eigen::Isometry3d
```

## What it does that plain ICP does not

* **Point-to-patch instead of point-to-point.** Every 0.25 m voxel stores a
  plane-aligned height image (BIEVR's "oriented height image") plus a COIN
  intensity image. The residual is the point-to-surface distance interpolated
  from that image, so LiDAR sampling (ring spacing of metres at range, no
  point-to-point correspondence) stops dominating the error.
* **Photometric residual** on the same correspondence: works where geometry is
  degenerate (flat ground, open park, corridor floor).
* **Coarse-to-fine pyramid** (0.25 / 0.5 / 1.0 / 2.0 m voxels): the convergence basin
  grows from ~0.5 m to 1-3 m, so a loop-closure prior does not need to be
  centimetre accurate.
* **Polish stage**: one extra solve on the finest level with a 10x tighter robust
  threshold, seeded by the converged pyramid pose. The robust threshold is the
  accuracy floor (2-3 cm residuals were being down-weighted by 8-10 %), but
  tightening it inside the pyramid destroys the basin (2.0 m / 20 deg prior: 4/4
  -> 0/4), so it is applied only after the minimum is found. Worth 30-60 % on the
  well-conditioned scenes (multi-building submap 1.64 -> 0.67 mm).
* **Yaw-sweep multi-hypothesis search** (on by default): a +-12 deg, 5-step yaw
  sweep is scored on the 0.5 m level and the best two candidates are refined
  through the pyramid. It is what makes a ground-dominated prior with a 20 deg
  yaw error converge (0/8 -> 8/8 in the test suite) instead of settling into a
  valid-looking but wrong local minimum.
* **No IMU, no de-distortion, no ROS.** The input clouds are assumed already
  de-distorted; unobservable directions are handled by eigen-projection of the
  normal equations instead of an inertial prior.
* **Scan-to-map reuse** for the SLAM case: the whole target side (pyramid,
  cylinders, k-NN planes, metric index) is built once by `bievr::prepareMap()`
  and every following frame is registered against it with `registerToMap()` -
  bit-identical results, 1.2-2.1x per frame on the accurate preset and
  1.9-4.0x on the realtime preset (`docs/REVIEW.md` 16).
* **Compute-principle tuning (round 15)**: the solver was profiled down to the
  kernel - k-NN plane queries 27 %, correspondence cascade 26 %, cylinder term 7 % of
  a frame - and it is *memory-latency* bound (a k-d query costs 460 ns for only 14
  dependent cache misses). Two bit-identical fixes survived: 64-byte tree nodes and
  de-duplicated voxel probes, -8.2 % CPU / -8 % wall on park/1 with byte-identical
  results over a 100-case battery. Six measured-and-rejected experiments, the
  thread-scaling numbers and the quantitative reason no CUDA backend is shipped are
  in `docs/REVIEW.md` section 17.
* **k-NN layout** — the plane index stores its points in tree order (`px_/py_/pz_`,
  `indices_` sequence preserved) so a leaf scan is three sequential streams instead of
  sixteen gathers: -7 % per query, bit-identical (same value, same tie-breaking). See
  §19 of `docs/REVIEW.md`.
* **Two-phase linearisation** — the point loop records each contribution and replays it
  in order, so the reduction is bit-identical while the evaluation is order-free (the
  prerequisite for batching the k-NN queries). SIMD was measured and rejected: `-mavx2`
  alone changes Eigen's reduction order. See §21 of `docs/REVIEW.md`.
* **Disjoint stage timings** — `refine_ms` (direct pyramid), `sweep_ms` (hypothesis
  scoring + candidate refinements) and `polish_ms` no longer overlap, so the stages add
  up to the frame; a realtime frame is ~50 % sweep bucket, ~35 % direct pyramid, ~13 %
  data preparation. See §20 of `docs/REVIEW.md`.
* **Model switches (round 25)** - the two auxiliary models can be turned off, on
  the map *and* per frame, and they are independent: `setUseCylinders(false)`
  (poles/trunks/pipes) and `setUsePointPlanes(false)` (per-point k-NN patch).
  With both off only the COIN-BIEVR voxel machinery runs. Measured cost on the
  analytic scenes (`docs/REVIEW.md` 27, 2 cores): cylinders 12-30 % of a realtime
  frame and 2-19 % of the map build, but they are what keeps a pole field from
  drifting by 0.1-2.7 mm; the k-NN plane is the *expensive* one (2-4x the cylinder
  probe, 35-64 % of a linearisation) and also what carries degenerate scenes, while
  on planar-rich industrial/indoor scans the pure-voxel mode measured both faster
  and more accurate. Turning the cylinders off is therefore **not** a large
  speed-up - pick the switches per scene class, and attack sweep/refine for
  latency.
* **Pure COIN-BIEVR as a first-class operating point (round 26)** -
  `PipelineConfig::makePureCoinBievr(preset)` turns off every model this port adds
  to the paper (cylinders, source cylinders, per-point k-NN planes), and
  `PipelineConfig::count_correspondences` reports which branch of the cascade each
  source point actually took (`PipelineResult::counts`). That diagnostic is how the
  accuracy question got an answer instead of an opinion: COIN-BIEVR's own residual
  (a height-image pixel) reaches only **3-11 % of a sparse source scan**, the
  voxel-plane fallback carries ~40 %, the k-NN plane 5-30 %, and 30-52 % of the
  cloud is left unmatched. Pure mode is 30-54 % faster but **15-60 % less accurate
  on structured scenes** (96-case battery, median 1.91 -> 2.25 mm), so it is a
  speed/accuracy operating point, not a ceiling. `docs/REVIEW.md` 28 has the
  histograms, the planarity-gate and point-to-line experiments (both measured as
  trades, not free wins) and the per-scene-class recommendations.
* **Upstream comparison, line by line (round 27)** - the reference
  (`ethz-asl/COIN-BIEVR`) **drops** every source point that resolves no height-image
  pixel and has no planarity test at all; the fallbacks this library adds are what
  keep 30-52 % of a sparse scan in the problem. The point-to-line fallback is now
  **on by default** (`line_weight = 0.5`, guarded by `structure_gate_fraction = 0.25`
  of a voxel edge): 96-case battery median 1.908 -> 1.757 mm, valid 86 -> 88/96,
  park/5's worst case 13.33 -> 4.21 mm, at the cost of the corridor's degenerate
  along-axis valley. Full difference table (11 rows: coverage, planarity, Jacobian,
  intensity mask, loss, basin, point selection, map update, smoothing, LM) and the
  "how to get the most accuracy" recipe are in `docs/REVIEW.md` 29.
* **Diagnostics for the back end**: correspondence ratio, mean robust cost,
  inlier ratio, fitness score, condition number, number of degenerate/weak
  directions, per-level reports, per-hypothesis costs.

## Accuracy (ground truth, synthetic LiDAR, 2 cm range noise)

| scene | target | initial error | success | mean translation error |
|---|---|---|---|---|
| park (40 m, trees, benches, 71 % ground) | single scan | 0.5 m / 5 deg | 4/4 | 3.16 mm |
| park | 5-scan submap | 0.5 m / 5 deg | 4/4 | 2.24 mm |
| park with dense vegetation (55 trees, 260 grass tufts) | single scan | 0.5 m / 5 deg | 4/4 | 1.96 mm |
| park with dense vegetation | 5-scan submap | 0.5 m / 5 deg | 4/4 | 1.27 mm |
| building street | single scan | 0.5 m / 5 deg | 4/4 | 2.21 mm |
| building street | 5-scan submap | 0.5 m / 5 deg | 4/4 | 1.41 mm |
| multi-building grid | single scan | 0.5 m / 5 deg | 4/4 | 2.24 mm |
| multi-building grid | 5-scan submap | 0.5 m / 5 deg | 4/4 | **0.70 mm** |
| industrial site | single scan | 0.5 m / 5 deg | 4/4 | 2.41 mm |
| industrial site | 5-scan submap | 0.5 m / 5 deg | 4/4 | **0.69 mm** |
| park / grove / multi-building / industrial | 5-scan submap | 2.0 m / 20 deg | 8/8 | 0.70-1.50 mm |
| park / grove / multi-building / industrial | 5-scan submap | 1.0 m / 10 deg | 16/16 | 0.56-2.25 mm |
| any scene | any | identity (no prior) | 0 | fails at ~5 m |

(4 seeds each, library defaults, `docs/COMPARISON.md` for the method-by-method
table. The basin is ~1-2 m / 20 deg: from an identity guess a 5 m jump is not
recovered by any of the five methods compared, BIEVR included.)

A street with two parallel building rows is observationally a corridor along its
axis (weakest scaled eigenvalue 4.9e-3 against 1.9e-2 for the park); a grid of
non-parallel blocks is 2.6x better conditioned (1.3e-2) and twice as accurate on
a submap (0.70 mm at the current defaults against 1.41 mm). `docs/REVIEW.md` section 5.6 explains why "more buildings"
only helps when the facades are not parallel, with the measured attempts that did
*not* help.

Full tables (including the deliberately degenerate corridor and open-field
scenes, timings and diagnostics): [docs/REVIEW.md](docs/REVIEW.md).
Runtime: 4-10 s per alignment at the round-6 defaults (60 k source points, yaw
sweep with three hypotheses, polish), single core. `search_initial_guess = false`
and `max_source_points = 30000` bring that back to 1.2-2 s at the cost of
0.3-0.5 mm and the yaw basin. GICP runs at 0.19 s, so this is the metric where
BIEVR is clearly the slowest.

## Documentation

* `docs/COMPARISON.md` - **head-to-head against independent implementations**
  (56 cases, 7 scenes incl. an industrial site and a dense-vegetation park,
  3 initial guesses): BIEVR is 4-20x more accurate than point-to-plane ICP,
  beats KISS-ICP outright (0/24 in every scene), is equal or better than GICP on
  5-scan submaps (multi-building 0.70 vs 0.75 mm, industrial 0.69 vs 1.49 mm) and
  0.65-2.4 mm behind on single scans, while winning the basin (20 deg yaw error
  8/8 vs 0/8), the corridor (8/24 vs 4/24) and the success record on realistic
  priors (multi-building 16/16 vs 15/16). Overall 93/168 against 88 for GICP and
  81 for point-to-plane ICP. No method - BIEVR included - solves a 5 m jump from
  an identity guess.
  (GICP and point-to-plane ICP from `small_gicp`, the official KISS-ICP) on
  bit-identical inputs, with the fairness notes and the honest caveats.
* `docs/计算逻辑详解.md` - **detailed Chinese walk-through of the whole
  computation** (data flow, patch fitting, residuals and Jacobians, LM, pyramid
  and correspondence cascade, degeneracy, validity, parameters, complexity,
  limitations, reproduction commands).
* [docs/PRINCIPLE.md](docs/PRINCIPLE.md) - the model, the residual derivation,
  the Jacobian, the LM/degeneracy scheme, the pyramid.
* [docs/API.md](docs/API.md) - both interfaces, all configuration knobs,
  loop-closure recipes.
* [docs/REVIEW.md](docs/REVIEW.md) - the self-audit: verification matrix, the
  logic bugs found and fixed, deviations from upstream, limitations, and the
  complete benchmark.

## Build

```bash
sudo apt install libeigen3-dev            # only hard dependency of the core
cmake -S . -B build -DBIEVR_BUILD_TESTS=ON
cmake --build build -j
./build/test_bievr                        # 20 tests / 381 checks
./build/benchmark                         # regenerates the tables of REVIEW.md
```

With the PCL front end (PCL >= 1.10, tested with 1.14):

```bash
sudo apt install libpcl-dev
cmake -S . -B build -DBIEVR_BUILD_PCL=ON -DBIEVR_BUILD_TESTS=ON
cmake --build build -j && ctest --test-dir build --output-on-failure
```

CMake integration from another project:

```cmake
find_package(bievr REQUIRED)              # after cmake --install
target_link_libraries(my_backend PRIVATE bievr::bievr)
```

## Recommended usage for loop closure

```cpp
reg.setInputVoxelSize(0.5);
reg.setNumPyramidLevels(3);
reg.setUseIntensity(true);                 // needs an intensity field
reg.setComputeFitnessMetrics(true);        // set false for maximum speed
reg.setSearchInitialGuess(true, 4.0, 20.0, 3, 9, 2);   // only without a prior

pcl::PointCloud<pcl::PointXYZI> aligned;
reg.align(aligned, prior.cast<float>());

const bool accept =
    reg.isAlignmentValid() &&              // converged + enough correspondences
    reg.getCorrespondenceRatio() > 0.3 &&  // 0.36-0.54 is what healthy pairs give
    reg.getNumWeakDirections() <= 1;       // 0 for well constrained scenes
```

Use a submap (>= 3-5 accumulated scans) as the target: single-scan targets have
a 3x lower correspondence ratio and roughly 5x the scatter.

## Limitations

* Degenerate geometry stays degenerate: a corridor's along-axis translation or
  an open field's in-plane translation cannot be recovered from LiDAR alone.
  The library reports `num_weak`/`condition_number` so that the caller can fuse
  an odometry prior instead of trusting the result.
* The hypothesis search is a grid; its spacing must be finer than the coarse
  level's basin (about 2x the coarsest voxel). For places with unknown
  orientation, seed it from place recognition.
* No motion de-distortion and no IMU: input clouds must be de-distorted.
* Range-dependent intensity calibration (raw Ouster returns, for example) is
  preprocessing; either compensate it upstream (as COIN-BIEVR's
  `intensity_projector` does) or use `setIntensityMaxRange()`.

## Relationship to COIN-BIEVR

The residual model, the voxel map (planes, bump and intensity images, masked
Gaussian smoothing), the intensity weight and the LM structure come from
[COIN-BIEVR](https://github.com/ethz-asl/COIN-BIEVR) (BIEVR-LIO + COIN,
ETH Zurich ASL). This project re-implements them without Ceres, TBB, OpenCV,
glog, yaml-cpp or ROS, adds the pyramid, the hypothesis search, the degeneracy
analysis and the PCL interface, and fixes several defects (see
[docs/REVIEW.md](docs/REVIEW.md) section 2).

## License

BSD-3-Clause, matching PCL and the upstream project. See [LICENSE](LICENSE).
