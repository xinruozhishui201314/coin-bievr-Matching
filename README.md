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
* **Yaw-sweep multi-hypothesis search** (on by default): a +-12 deg, 5-step yaw
  sweep is scored on the 0.5 m level and the best two candidates are refined
  through the pyramid. It is what makes a ground-dominated prior with a 20 deg
  yaw error converge (0/8 -> 8/8 in the test suite) instead of settling into a
  valid-looking but wrong local minimum.
* **No IMU, no de-distortion, no ROS.** The input clouds are assumed already
  de-distorted; unobservable directions are handled by eigen-projection of the
  normal equations instead of an inertial prior.
* **Diagnostics for the back end**: correspondence ratio, mean robust cost,
  inlier ratio, fitness score, condition number, number of degenerate/weak
  directions, per-level reports, per-hypothesis costs.

## Accuracy (ground truth, synthetic LiDAR, 2 cm range noise)

| scene | target | initial error | success | mean translation error |
|---|---|---|---|---|
| park (40 m, trees, benches, 71 % ground) | 5-scan submap | 0 (exact) | 5/5 | 2.3 mm |
| park | 5-scan submap | 1.0 m / 10 deg | 5/5 | 1.6 mm |
| park | single scan | 1.0 m / 10 deg | 5/5 | 3.1 mm |
| park | single scan (intensity on) | 2.0 m / 20 deg | 5/5 | 3.2 mm |
| building block (50 m, 4 floors) | 5-scan submap | 0 (exact) | 5/5 | 2.3 mm |
| building block | 5-scan submap | 1.0 m / 10 deg | 5/5 | 2.1 mm |
| building block | single scan | 0.2 m / 2 deg | 5/5 | 8.2 mm |
| building block | single scan | 1.0 m / 10 deg | 4/5 | 223 mm (1 failure) |
| building block, prior 3 m / 15 deg, yaw sweep on | 5-scan submap | 3 m / 15 deg | 2/2 | 6.0 mm |
| park / street / multi-building / industrial, prior 2 m / 20 deg, yaw sweep on | 5-scan submap | 2.0 m / 20 deg | 8/8 | 0.9-2.2 mm |
| the same four scenes, yaw sweep off | 5-scan submap | 2.0 m / 20 deg | 0/8 | 1609-2429 mm |

A street with two parallel building rows is observationally a corridor along its
axis (weakest scaled eigenvalue 4.9e-3 against 1.9e-2 for the park); a grid of
non-parallel blocks is 2.6x better conditioned (1.3e-2) and twice as accurate on
a submap (1.3 mm). `docs/REVIEW.md` section 5.6 explains why "more buildings"
only helps when the facades are not parallel, with the measured attempts that did
*not* help.

Full tables (including the deliberately degenerate corridor and open-field
scenes, timings and diagnostics): [docs/REVIEW.md](docs/REVIEW.md).
Runtime: 1.2-1.9 s per alignment with the search disabled, 2.1-3.4 s with the
default yaw sweep, single core (a four-level pyramid at a 0.25 m finest voxel
costs ~2x the old three-level 0.5 m configuration and buys the 56x improvement of
section 5.5 of the review; the sweep buys the 20 deg yaw basin for another 1 s).

## Documentation

* `docs/COMPARISON.md` - **head-to-head against independent implementations**
  (48 cases, 6 scenes incl. an industrial site, 3 initial guesses): BIEVR is
  4-20x more accurate than point-to-plane ICP, beats KISS-ICP outright, and
  against GICP it is comparable at a good prior while winning the basin
  (20 deg yaw error 8/8 vs 0/8), the cold start (43/48 at 32 mm vs 39/48 at
  65 mm) and the degenerate scenes. Overall 115/144 successes against 102 for
  GICP (1 m gate) and 107 for point-to-plane ICP.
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
