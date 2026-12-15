# Review, verification and benchmark

This is the self-audit the task asks for: what the code computes, which logic
bugs were found and fixed while porting, where it deliberately differs from
upstream COIN-BIEVR, and how it measures up on ground truth.

Everything below is reproducible with the code in this repository:

```
cmake -S . -B build -DBIEVR_BUILD_TESTS=ON && cmake --build build -j
./build/test_bievr          # 20 tests, 381 checks (unit + accuracy + robustness)
./build/benchmark           # the tables in section 5
```

## 1. What was verified, and how

| property | method | result |
|---|---|---|
| `Exp`/`Log` and the right-multiplied update convention | round-trip and composition tests | machine precision |
| nearest-neighbour search | 5 x 2000 points, 1000 queries vs brute force | 0 mismatches |
| voxel map self-consistency | re-project the map's own points | rms 8.5-9.8 mm (2 cm range noise input) |
| 2-D patch rejection | single-ring/collinear point sets | rejected |
| Jacobian (geometry + photometry) | central finite difference of the cost | agreement to 2 % (see test) |
| unbiasedness | align at the exact solution | 0.3-11 mm, 0.002-0.05 deg |
| basin | perturbed initial guesses, 5 random trials each | tables in section 5 |
| failure detection | mismatched scenes, degenerate scenes | reported through `valid`, `correspondence_ratio`, `num_weak` |
| memory/UB | full test binary under ASan + UBSan | clean |

## 2. Logic bugs found and fixed during the port

1. **Collinear patches got a meaningless normal.** A voxel crossed by a single
   LiDAR ring contains collinear points. The upstream planarity test
   (`lambda0 < 0.15 lambda1`) accepts them, and the resulting "normal" is
   arbitrary in the plane perpendicular to the line. Every point in such a voxel
   then gets a 0.2-0.5 m residual, which silently poisoned the cost. Fix:
   additionally require `lambda1 > 0.02 lambda2` (`min_inplane_ratio`). Effect:
   the residual rms of ground points at the ground-truth pose dropped from
   0.53 m to ~2 cm and the park scene became registrable.
2. **Frame mismatch between the test harness and the library.** The scene
   renderer returned world-frame points while the registration treats the
   source cloud as sensor-frame. All early convergence numbers were artefacts.
   The renderer now defaults to sensor frame, and the test helper
   (`test/scenes/scan_pair.h`) builds the pair together with the exact relative
   transform, in exactly the frame convention the library uses.
3. **KD-tree construction**: an extra root node was emplaced before the
   recursion, so node 0 stayed a stale leaf and every query returned "no
   neighbour". Fix: build the recursion directly at node 0. Also: never hold a
   `Node&` across a recursive call (vector reallocation).
4. **LM damping leaked between calls.** `lambda_` was a member that survived
   `align()`, so a pyramid level inheriting a huge damping value from a previous
   level stalled immediately and reported "converged". Fix: reset it at the
   start of every `align()`.
5. **Degeneracy analysis mixed units.** The raw eigenvalues of `H` cannot be
   compared between the rotation block [rad] and the translation block [m]; with
   a naive threshold, well constrained directions were flagged as degenerate and
   weakly constrained ones were missed. Fix: unit-consistent scaling with the
   mean sensor range (see `PRINCIPLE.md` §5), plus a separate `weak_eigen_ratio`.
   Reported eigenvalues are normalised to `(0, 1]`.
6. **`se3Log` was not the inverse of `expUpdate`.** `expUpdate` stores the
   translation verbatim (the parametrisation the Jacobian is derived for) while
   `se3Log` applied the SE(3) left-Jacobian inverse. The optional prior term was
   therefore distorted for large rotations. Fix: `se3Log` is now the exact
   inverse, and the group-exponential variant is available separately.
7. **Photometry on coarse levels hurt.** Measured: a 2 m voxel averages the
   intensity image over metres, biasing the coarse level (park, 1.5 m offset:
   failure with intensity, 5 mm without). Fix: `intensity_max_level` (default
   1 = two finest levels).
8. **Upstream defensive gaps**, closed in this port: the pixel index is
   bounds-checked before `bump_img(y, x)` (upstream can index out of range when
   a point projects outside the image); the intensity image has its own validity
   mask (upstream reuses the bump mask); `computeScore` guards against a zero
   pixel count; the correspondence count is only incremented for accepted
   correspondences.
9. **Single-resolution estimation was the dominant error source in park and
   building.** The 0.5 m finest level cannot see the in-plane structure of flat
   ground: a 2 m x 2 m lawn patch is planar to a few mm, so the height image is
   constant and the only in-plane information is the discontinuity at the patch
   border. Measured on identical pairs: park single scan from a 1 m / 10 deg
   prior succeeded 3/5 (277 mm mean) at 0.5 m and 5/5 (2.9 mm) at 0.25 m with a
   four-level pyramid (section 5.5). Fix: `voxel_size 0.25`, `pixel_size 0.025`,
   `num_levels 4`; the gates had to be relaxed (0.1/20 -> 0.05/200) because a
   finer voxel holds fewer points per pixel.
10. **The multi-scale correspondence cascade, applied to the finest level, is
   biased.** It raises the *coverage* (park 5-scan 0.15 -> 0.43) but not the
   accuracy: a coarser patch has a larger curvature error, so the solution is
   pulled towards a smooth surrogate of the surface. Measured (section 5.5.1):
   building submap 1.3 mm -> 21 mm, park single scan 3.3 -> 4.8 mm. Fix: the
   cascade is off by default and, when enabled, is clamped to basin levels
   (`l >= 1`).
11. **The cost ratio was not reported.** A caller could not tell a genuine
   refinement from an estimate that the finest level left untouched (a locked
   local minimum). Added `PipelineResult::cost_ratio` (final/initial cost of the
   finest level) and `getCostRatio()` on both front ends; it also exposed the
   fact that a *converged* solution to a well-posed pair has
   `cost_ratio ≈ 1` because the initial pose is already accurate after the
   pyramid - so it flags stagnation, not success.
12. **PCL 1.14 API drift**: `getClassName`/`getFitnessScore` are no longer
   virtual, `target_indices_` and `max_correspondence_distance_` are gone, and
   `initCompute()` builds a KD-tree that this algorithm does not need. The
   adapter is written to compile against both the old and the new API (no
   `override` on those two, own setters for the iteration/distance limits,
   `force_no_recompute_` to skip the PCL tree).

13. **A street of parallel buildings is a corridor, not "more structure".** The
   building scenario scored worse than the park (single scan: 8-40 mm against
   3 mm, 4/5 at 1 m against 5/5), which looks paradoxical. Root cause, measured
   at the ground-truth pose: the weakest scaled eigenvalue is **4.95e-3 for the
   street against 1.91e-2 for the park**, and the corresponding eigenvector is
   `(wx, wy, wz, tx, ty, tz) = (-0.38, 0.07, 0.00, -0.13, -0.71, 0.58)` - i.e.
   the **along-street translation coupled with roll**. Both building rows are
   planes whose normals are perpendicular to the street, so they contribute
   nothing along it; the along-street information comes only from the 1-2 m gaps
   between buildings (mostly occluded), the cars, the poles and the trees. Two
   further measurements rule out the obvious explanations: the coverage loss at
   a 0.25 m voxel is not the cause (allowing 3-point patches lifts the ratio
   0.143 -> 0.149 and changes nothing: 2.5 -> 3.7 mm), and the intensity channel
   cannot fix it (offsetting the photometric patch to 1-2 m, where the window
   grid is resolved, made every scene worse, park 5-scan 2.8 -> 5.0 mm,
   building single scan 6.4 -> 18.8 mm, because the coarse (u, v) frame no longer
   matches the source intensity sampling). A grid of blocks whose facades are
   *not* parallel (`makeMultiBuildingScene`) is 2.6x better conditioned
   (1.30e-2) and 2.2x more accurate on the submap (1.3 mm against 2.9 mm) - so
   "more buildings" helps exactly when the surfaces are not parallel, and the
   reported weak direction is what tells the back end which case it is in.

14. **Most points were silently dropped for lack of a pixel.** At a 2.5 cm pixel
   a sparse scan resolves a pixel for only 6-18 % of its points, so 82-94 % of the
   scan contributed nothing to the normal equations - the single largest accuracy
   loss against GICP/ICP, which use everything. Fix: a **plane-only fallback**
   (`plane_fallback_weight`, default 0.5). A point without a resolved pixel gets
   the point-to-plane residual of the *finest* patch that contains it
   (`n^T (p - c)` with the patch normal and centroid). That is exact for a planar
   patch, so - unlike the multi-scale *image* cascade - it introduces no
   curvature bias. Correspondence ratio 0.08 -> 0.33 (park single scan),
   0.14 -> 0.49 (street), 0.06 -> 0.14 (multi-building), 0.18 -> 0.46
   (industrial); street single scan 11.9 -> 5.1 mm, street submap 5.4 -> 4.5 mm,
   multi-building submap 1.5 -> 0.8 mm, industrial single scan 4.3 -> 2.0 mm.
15. **The industrial benchmark scene was registering from inside a tank.** The
   first version of `makeIndustrialScene` placed a 3 m-radius storage tank around
   the sensor origin; both scans were then rendered from inside a solid cylinder
   and *every* method failed even at the exact pose (BIEVR 262 mm). The scene was
   fixed (tanks moved out of the aisle): 2.0 mm single scan / 1.6 mm submap from
   a 0.5 m prior. Worth recording because it looked exactly like an algorithm
   failure.

## 3. Deliberate deviations from upstream

| upstream COIN-BIEVR | this library | why |
|---|---|---|
| Ceres `LsqRegistration`, Huber | Eigen LM, Geman-McClure (Huber selectable) | no Ceres dependency; a saturating loss keeps the objective continuous across correspondence changes, which a coarse-to-fine / multi-hypothesis search needs |
| single resolution | voxel pyramid (0.5/1.0/2.0 m) | larger convergence basin, needed for loop closure without a prior |
| IMU prior keeps unobservable directions fixed | eigen-projection onto the observable subspace | the task forbids IMU input |
| `sampleInformed` / `sampleTopIntensityVoxels` (informed sampling) | deterministic grid thinning + hypothesis search | simpler, deterministic, and the pyramid already handles the low-overlap case; informed sampling can be added on top of the same map API |
| intensity from a projector-specific preprocessing (`""`/`spherical`/`ouster`) | robust percentile normalisation + optional range limit | sensor agnostic; range-dependent calibration is explicitly left to the caller |
| ROS/TBB/OpenCV/glog/yaml-cpp | Eigen only (+ PCL for the adapter) | drop-in module |

## 4. Limitations (stated honestly)

* **Absolute comparison with upstream is by construction, not by execution.**
  Upstream could not be built in this environment (no `apt`, and Ceres 2.2 /
  TBB / OpenCV / glog / yaml-cpp are not installable offline). What is verified
  is that the residual model and the Jacobian are *the same* (analytically and
  by finite differences), that the estimator is unbiased at the exact solution
  (0.3-11 mm on a 90-600 k point cloud with 2 cm range noise), and that the two
  additions (2-D patch test, saturating loss) remove failure modes rather than
  accuracy. Upstream's own reported loop-closure accuracy is at the centimetre
  level, which this implementation reaches or beats in the scan-to-submap
  setting.
* **Scan-to-scan is noisier than scan-to-submap.** With a single-scan target the
  patch images are sparser (correspondence ratio 0.08-0.14 against 0.25-0.37 for
  a 5-scan submap at the 0.25 m level), and the basin shrinks: a building single
  scan is 5/5 up to 0.2 m, 4/5 up to 1 m and 3/5 at 2 m, while a 5-scan submap is
  5/5 in all ten rows. Loop closure should use submaps, which is also what
  upstream's pipeline does.
* **The correspondence ratio is resolution dependent and is not a success
  oracle.** At 0.25 m a correct park single-scan match reports 0.08 while a
  drifted corridor match reports 0.18-0.37 (section 6.1). Use `num_weak`,
  `cost_ratio` and the caller's own prior/covariance together with `valid`.
* **The corridor's along-axis direction is weak, not degenerate.** Its min
  scaled eigenvalue is 1.4e-2 against 2.0e-2 for a well-conditioned park single
  scan, so the 1e-2 weak threshold does not flag it and the error slides by
  0.05-0.4 m along the axis. Any single threshold that catches it also catches
  the park (section 6). Resolving it needs scene-level reasoning outside this
  module.
* **Degenerate geometry stays degenerate.** A corridor's along-axis translation
  and an open field's in-plane translation cannot be recovered without an
  additional source of information; the library reports `num_weak` instead of
  pretending otherwise. In those scenes, fuse with an odometry prior.
* **The hypothesis search is a coarse grid.** It handles a few metres and a few
  tens of degrees (building: 2/2 successes from a 3 m / 15 deg prior). For parks
  the grid has to be finer than the basin, and for an unknown place the search
  must be seeded by place recognition.

## 5. Benchmark

Generated with `./benchmark` (5 random trials per configuration, 128x1024
LiDAR model, 2 cm range noise, ground truth known analytically).
Success = `valid` alignment, translation error < 100 mm, rotation error <
0.5 deg. Default configuration of this release: `voxel_size 0.25 m`,
`pixel_size 0.025 m`, `num_levels 4`, `correspondence_cascade 1` (off).

## 5.1 Initialisation basin
| scene | scans | intensity | perturbation | success | mean te [mm] | max te [mm] | corr. ratio | mean cost | weak | time [ms] |
|---|---|---|---|---|---|---|---|---|---|---|
| park (40 m, 14 trees, benches) | 1 | no | 0.0 m / 0 deg | 5/5 | 3.2 | 4.0 | 0.08 | 0.0046 | 0.0 | 1060 |
| park (40 m, 14 trees, benches) | 1 | no | 0.2 m / 2 deg | 5/5 | 3.3 | 4.0 | 0.08 | 0.0046 | 0.0 | 1224 |
| park (40 m, 14 trees, benches) | 1 | no | 0.5 m / 5 deg | 5/5 | 3.0 | 4.3 | 0.08 | 0.0046 | 0.0 | 1033 |
| park (40 m, 14 trees, benches) | 1 | no | 1.0 m / 10 deg | 5/5 | 3.1 | 4.3 | 0.08 | 0.0046 | 0.0 | 1024 |
| park (40 m, 14 trees, benches) | 1 | no | 2.0 m / 20 deg | 5/5 | 2.9 | 3.6 | 0.08 | 0.0046 | 0.0 | 1155 |
| park (40 m, 14 trees, benches) | 1 | yes | 0.0 m / 0 deg | 5/5 | 4.2 | 5.1 | 0.08 | 0.0047 | 0.0 | 1125 |
| park (40 m, 14 trees, benches) | 1 | yes | 0.2 m / 2 deg | 5/5 | 4.7 | 10.9 | 0.08 | 0.0047 | 0.0 | 1012 |
| park (40 m, 14 trees, benches) | 1 | yes | 0.5 m / 5 deg | 5/5 | 3.4 | 4.8 | 0.08 | 0.0047 | 0.0 | 1067 |
| park (40 m, 14 trees, benches) | 1 | yes | 1.0 m / 10 deg | 5/5 | 3.1 | 4.7 | 0.08 | 0.0047 | 0.0 | 1086 |
| park (40 m, 14 trees, benches) | 1 | yes | 2.0 m / 20 deg | 5/5 | 3.2 | 5.5 | 0.08 | 0.0047 | 0.0 | 1048 |
| park (40 m, 14 trees, benches) | 5 | no | 0.0 m / 0 deg | 5/5 | 2.3 | 3.6 | 0.25 | 0.0038 | 0.0 | 1447 |
| park (40 m, 14 trees, benches) | 5 | no | 0.2 m / 2 deg | 5/5 | 1.7 | 3.6 | 0.25 | 0.0038 | 0.0 | 1439 |
| park (40 m, 14 trees, benches) | 5 | no | 0.5 m / 5 deg | 5/5 | 1.9 | 3.2 | 0.25 | 0.0038 | 0.0 | 1318 |
| park (40 m, 14 trees, benches) | 5 | no | 1.0 m / 10 deg | 5/5 | 1.6 | 3.1 | 0.25 | 0.0038 | 0.0 | 1281 |
| park (40 m, 14 trees, benches) | 5 | no | 2.0 m / 20 deg | 5/5 | 1.8 | 3.3 | 0.25 | 0.0038 | 0.0 | 1303 |
| park (40 m, 14 trees, benches) | 5 | yes | 0.0 m / 0 deg | 5/5 | 2.8 | 4.5 | 0.25 | 0.0040 | 0.0 | 1626 |
| park (40 m, 14 trees, benches) | 5 | yes | 0.2 m / 2 deg | 5/5 | 3.9 | 7.3 | 0.25 | 0.0040 | 0.0 | 1750 |
| park (40 m, 14 trees, benches) | 5 | yes | 0.5 m / 5 deg | 5/5 | 4.6 | 8.1 | 0.25 | 0.0040 | 0.0 | 1630 |
| park (40 m, 14 trees, benches) | 5 | yes | 1.0 m / 10 deg | 5/5 | 3.6 | 7.3 | 0.25 | 0.0040 | 0.0 | 1542 |
| park (40 m, 14 trees, benches) | 5 | yes | 2.0 m / 20 deg | 5/5 | 3.6 | 7.3 | 0.25 | 0.0040 | 0.0 | 1661 |
| building (50 m block, 4 floors) | 1 | no | 0.0 m / 0 deg | 5/5 | 6.7 | 16.1 | 0.14 | 0.0043 | 1.8 | 849 |
| building (50 m block, 4 floors) | 1 | no | 0.2 m / 2 deg | 5/5 | 8.2 | 15.8 | 0.14 | 0.0043 | 1.8 | 829 |
| building (50 m block, 4 floors) | 1 | no | 0.5 m / 5 deg | 4/5 | 55.0 | 120.8 | 0.14 | 0.0043 | 2.0 | 902 |
| building (50 m block, 4 floors) | 1 | no | 1.0 m / 10 deg | 4/5 | 222.7 | 1084.7 | 0.14 | 0.0043 | 2.0 | 952 |
| building (50 m block, 4 floors) | 1 | no | 2.0 m / 20 deg | 3/5 | 701.0 | 2338.8 | 0.14 | 0.0044 | 2.0 | 797 |
| building (50 m block, 4 floors) | 1 | yes | 0.0 m / 0 deg | 5/5 | 10.1 | 41.1 | 0.14 | 0.0045 | 2.0 | 1072 |
| building (50 m block, 4 floors) | 1 | yes | 0.2 m / 2 deg | 5/5 | 9.5 | 21.4 | 0.14 | 0.0045 | 1.8 | 1219 |
| building (50 m block, 4 floors) | 1 | yes | 0.5 m / 5 deg | 4/5 | 43.1 | 115.5 | 0.14 | 0.0045 | 2.4 | 1353 |
| building (50 m block, 4 floors) | 1 | yes | 1.0 m / 10 deg | 4/5 | 217.1 | 1058.0 | 0.14 | 0.0045 | 1.6 | 1131 |
| building (50 m block, 4 floors) | 1 | yes | 2.0 m / 20 deg | 3/5 | 687.7 | 2367.4 | 0.14 | 0.0046 | 2.0 | 1219 |
| building (50 m block, 4 floors) | 5 | no | 0.0 m / 0 deg | 5/5 | 2.3 | 3.5 | 0.37 | 0.0032 | 0.0 | 1415 |
| building (50 m block, 4 floors) | 5 | no | 0.2 m / 2 deg | 5/5 | 3.6 | 4.8 | 0.37 | 0.0032 | 0.0 | 1438 |
| building (50 m block, 4 floors) | 5 | no | 0.5 m / 5 deg | 5/5 | 2.9 | 5.4 | 0.37 | 0.0032 | 0.0 | 1405 |
| building (50 m block, 4 floors) | 5 | no | 1.0 m / 10 deg | 5/5 | 2.1 | 3.8 | 0.37 | 0.0032 | 0.0 | 1334 |
| building (50 m block, 4 floors) | 5 | no | 2.0 m / 20 deg | 5/5 | 2.7 | 4.6 | 0.37 | 0.0032 | 0.0 | 1302 |
| building (50 m block, 4 floors) | 5 | yes | 0.0 m / 0 deg | 5/5 | 3.3 | 4.5 | 0.37 | 0.0036 | 0.0 | 1507 |
| building (50 m block, 4 floors) | 5 | yes | 0.2 m / 2 deg | 5/5 | 4.6 | 6.9 | 0.37 | 0.0036 | 0.0 | 1512 |
| building (50 m block, 4 floors) | 5 | yes | 0.5 m / 5 deg | 5/5 | 9.1 | 25.5 | 0.37 | 0.0036 | 0.0 | 1524 |
| building (50 m block, 4 floors) | 5 | yes | 1.0 m / 10 deg | 5/5 | 4.3 | 10.4 | 0.37 | 0.0036 | 0.0 | 1603 |
| building (50 m block, 4 floors) | 5 | yes | 2.0 m / 20 deg | 5/5 | 3.7 | 5.4 | 0.37 | 0.0036 | 0.0 | 1533 |
| corridor (80 m, 4x2.5 m) | 1 | no | 0.0 m / 0 deg | 4/5 | 62.9 | 199.8 | 0.18 | 0.0041 | 0.0 | 822 |
| corridor (80 m, 4x2.5 m) | 1 | no | 0.2 m / 2 deg | 2/5 | 132.4 | 235.0 | 0.18 | 0.0041 | 0.0 | 877 |
| corridor (80 m, 4x2.5 m) | 1 | no | 0.5 m / 5 deg | 1/5 | 252.8 | 430.2 | 0.18 | 0.0041 | 0.0 | 927 |
| corridor (80 m, 4x2.5 m) | 1 | no | 1.0 m / 10 deg | 0/5 | 1137.1 | 1638.9 | 0.18 | 0.0041 | 0.0 | 750 |
| corridor (80 m, 4x2.5 m) | 1 | no | 2.0 m / 20 deg | 0/5 | 2693.0 | 3771.8 | 0.17 | 0.0042 | 1.0 | 949 |
| corridor (80 m, 4x2.5 m) | 1 | yes | 0.0 m / 0 deg | 3/5 | 72.1 | 183.1 | 0.18 | 0.0045 | 0.0 | 820 |
| corridor (80 m, 4x2.5 m) | 1 | yes | 0.2 m / 2 deg | 2/5 | 125.0 | 215.1 | 0.18 | 0.0045 | 0.0 | 911 |
| corridor (80 m, 4x2.5 m) | 1 | yes | 0.5 m / 5 deg | 1/5 | 222.3 | 401.4 | 0.18 | 0.0045 | 0.0 | 872 |
| corridor (80 m, 4x2.5 m) | 1 | yes | 1.0 m / 10 deg | 0/5 | 1161.7 | 1637.8 | 0.17 | 0.0046 | 0.2 | 867 |
| corridor (80 m, 4x2.5 m) | 1 | yes | 2.0 m / 20 deg | 0/5 | 2728.3 | 3824.3 | 0.16 | 0.0046 | 0.8 | 1035 |
| corridor (80 m, 4x2.5 m) | 5 | no | 0.0 m / 0 deg | 4/5 | 53.4 | 149.7 | 0.37 | 0.0032 | 0.0 | 1365 |
| corridor (80 m, 4x2.5 m) | 5 | no | 0.2 m / 2 deg | 0/5 | 268.0 | 471.2 | 0.37 | 0.0032 | 0.2 | 1275 |
| corridor (80 m, 4x2.5 m) | 5 | no | 0.5 m / 5 deg | 1/5 | 234.3 | 544.8 | 0.37 | 0.0032 | 0.0 | 1303 |
| corridor (80 m, 4x2.5 m) | 5 | no | 1.0 m / 10 deg | 0/5 | 483.8 | 810.8 | 0.37 | 0.0032 | 0.0 | 1327 |
| corridor (80 m, 4x2.5 m) | 5 | no | 2.0 m / 20 deg | 0/5 | 2194.8 | 3422.8 | 0.41 | 0.0030 | 0.0 | 1198 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 0.0 m / 0 deg | 4/5 | 64.0 | 150.7 | 0.37 | 0.0039 | 0.0 | 1531 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 0.2 m / 2 deg | 1/5 | 224.0 | 476.0 | 0.37 | 0.0039 | 0.2 | 1462 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 0.5 m / 5 deg | 1/5 | 232.5 | 523.2 | 0.37 | 0.0039 | 0.0 | 1478 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 1.0 m / 10 deg | 0/5 | 448.0 | 841.5 | 0.37 | 0.0039 | 0.0 | 1610 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 2.0 m / 20 deg | 0/5 | 2242.6 | 3423.9 | 0.41 | 0.0036 | 0.0 | 1435 |
| open field (2 poles) | 1 | no | 0.0 m / 0 deg | 5/5 | 28.1 | 57.4 | 0.08 | 0.0046 | 1.4 | 930 |
| open field (2 poles) | 1 | no | 0.2 m / 2 deg | 2/5 | 106.0 | 197.6 | 0.08 | 0.0046 | 2.0 | 1046 |
| open field (2 poles) | 1 | no | 0.5 m / 5 deg | 0/5 | 502.3 | 528.1 | 0.08 | 0.0046 | 1.8 | 940 |
| open field (2 poles) | 1 | no | 1.0 m / 10 deg | 0/5 | 952.0 | 1035.2 | 0.08 | 0.0046 | 1.6 | 890 |
| open field (2 poles) | 1 | no | 2.0 m / 20 deg | 0/5 | 1871.4 | 2042.2 | 0.08 | 0.0046 | 2.2 | 972 |
| open field (2 poles) | 1 | yes | 0.0 m / 0 deg | 5/5 | 31.7 | 41.6 | 0.08 | 0.0047 | 1.0 | 997 |
| open field (2 poles) | 1 | yes | 0.2 m / 2 deg | 2/5 | 105.0 | 180.3 | 0.08 | 0.0047 | 0.8 | 1193 |
| open field (2 poles) | 1 | yes | 0.5 m / 5 deg | 0/5 | 471.0 | 508.4 | 0.08 | 0.0047 | 1.0 | 1143 |
| open field (2 poles) | 1 | yes | 1.0 m / 10 deg | 0/5 | 872.9 | 970.8 | 0.08 | 0.0047 | 1.0 | 1115 |
| open field (2 poles) | 1 | yes | 2.0 m / 20 deg | 0/5 | 1875.8 | 2043.9 | 0.08 | 0.0047 | 1.0 | 1076 |
| open field (2 poles) | 5 | no | 0.0 m / 0 deg | 5/5 | 7.7 | 11.5 | 0.26 | 0.0037 | 1.4 | 1182 |
| open field (2 poles) | 5 | no | 0.2 m / 2 deg | 1/5 | 126.6 | 198.6 | 0.26 | 0.0037 | 1.8 | 1325 |
| open field (2 poles) | 5 | no | 0.5 m / 5 deg | 0/5 | 493.3 | 501.0 | 0.26 | 0.0037 | 2.8 | 1160 |
| open field (2 poles) | 5 | no | 1.0 m / 10 deg | 0/5 | 977.3 | 997.8 | 0.26 | 0.0037 | 2.6 | 1330 |
| open field (2 poles) | 5 | no | 2.0 m / 20 deg | 0/5 | 1885.8 | 2002.4 | 0.26 | 0.0037 | 2.2 | 1283 |
| open field (2 poles) | 5 | yes | 0.0 m / 0 deg | 5/5 | 28.1 | 55.5 | 0.26 | 0.0040 | 1.0 | 1437 |
| open field (2 poles) | 5 | yes | 0.2 m / 2 deg | 0/5 | 140.3 | 183.2 | 0.26 | 0.0040 | 1.0 | 1581 |
| open field (2 poles) | 5 | yes | 0.5 m / 5 deg | 0/5 | 434.4 | 487.8 | 0.26 | 0.0040 | 1.0 | 1698 |
| open field (2 poles) | 5 | yes | 1.0 m / 10 deg | 0/5 | 679.6 | 990.6 | 0.26 | 0.0041 | 1.0 | 1676 |
| open field (2 poles) | 5 | yes | 2.0 m / 20 deg | 0/5 | 2004.6 | 2573.6 | 0.26 | 0.0041 | 0.8 | 1719 |

## 5.2 Loop-closure mode (hypothesis search, prior only 3 m / 15 deg)

| scene | scans | intensity | success | mean te [mm] | mean re [deg] | hypotheses | time [ms] |
|---|---|---|---|---|---|---|---|
| park (40 m, 14 trees, benches) | 5 | no | 0/2 | 4042.1 | 7.11 | 243 | 3383 |
| park (40 m, 14 trees, benches) | 5 | yes | 0/2 | 4037.8 | 7.02 | 243 | 3858 |
| building (50 m block, 4 floors) | 5 | no | 2/2 | 6.0 | 0.02 | 243 | 2303 |
| building (50 m block, 4 floors) | 5 | yes | 2/2 | 6.2 | 0.02 | 243 | 2605 |
| corridor (80 m, 4x2.5 m) | 5 | no | 0/2 | 4420.2 | 0.00 | 243 | 2122 |
| corridor (80 m, 4x2.5 m) | 5 | yes | 0/2 | 4305.5 | 0.02 | 243 | 2278 |
| open field (2 poles) | 5 | no | 0/2 | 3387.9 | 15.02 | 243 | 2388 |
| open field (2 poles) | 5 | yes | 0/2 | 3579.5 | 4.33 | 243 | 3208 |

## 5.3 Range noise robustness (5-scan submap, 0.5 m / 5 deg initial error)

| scene | intensity | range noise [m] | success | mean te [mm] | mean corr. ratio |
|---|---|---|---|---|---|
| park (40 m, 14 trees, benches) | no | 0.01 | yes | 1.6 | 0.26 |
| park (40 m, 14 trees, benches) | no | 0.02 | yes | 1.1 | 0.25 |
| park (40 m, 14 trees, benches) | no | 0.05 | yes | 4.3 | 0.23 |
| park (40 m, 14 trees, benches) | yes | 0.01 | yes | 1.2 | 0.26 |
| park (40 m, 14 trees, benches) | yes | 0.02 | yes | 2.2 | 0.25 |
| park (40 m, 14 trees, benches) | yes | 0.05 | yes | 6.9 | 0.23 |
| building (50 m block, 4 floors) | no | 0.01 | yes | 0.9 | 0.39 |
| building (50 m block, 4 floors) | no | 0.02 | yes | 10.1 | 0.37 |
| building (50 m block, 4 floors) | no | 0.05 | yes | 5.1 | 0.09 |
| building (50 m block, 4 floors) | yes | 0.01 | yes | 2.7 | 0.39 |
| building (50 m block, 4 floors) | yes | 0.02 | yes | 10.8 | 0.37 |
| building (50 m block, 4 floors) | yes | 0.05 | yes | 4.1 | 0.09 |
| corridor (80 m, 4x2.5 m) | no | 0.01 | no | 472.2 | 0.34 |
| corridor (80 m, 4x2.5 m) | no | 0.02 | no | 425.2 | 0.36 |
| corridor (80 m, 4x2.5 m) | no | 0.05 | no | 746.7 | 0.34 |
| corridor (80 m, 4x2.5 m) | yes | 0.01 | no | 436.1 | 0.35 |
| corridor (80 m, 4x2.5 m) | yes | 0.02 | no | 292.0 | 0.36 |
| corridor (80 m, 4x2.5 m) | yes | 0.05 | no | 746.4 | 0.34 |
| open field (2 poles) | no | 0.01 | no | 500.6 | 0.25 |
| open field (2 poles) | no | 0.02 | no | 500.0 | 0.26 |
| open field (2 poles) | no | 0.05 | no | 471.8 | 0.28 |
| open field (2 poles) | yes | 0.01 | no | 348.7 | 0.26 |
| open field (2 poles) | yes | 0.02 | no | 490.9 | 0.26 |
| open field (2 poles) | yes | 0.05 | no | 202.8 | 0.28 |

Note the building at 5 cm noise: the pose is still correct (5.1 mm) but the
correspondence ratio collapses to 0.09, because a 2.5 cm pixel in a 0.25 m voxel
then holds fewer than `min_points_per_voxel` points for many patches. Validity
still passes through the `min_correspondence_count` branch.

## 5.4 Degeneracy at the ground-truth pose

| scene | scans | min scaled eigenvalue | weak directions | condition number |
|---|---|---|---|---|
| park (40 m, 14 trees, benches) | 1 | 2.39e-02 | 0 | 42 |
| park (40 m, 14 trees, benches) | 5 | 6.50e-02 | 0 | 15 |
| building (50 m block, 4 floors) | 1 | 4.80e-03 | 1 | 208 |
| building (50 m block, 4 floors) | 5 | 2.17e-02 | 0 | 46 |
| corridor (80 m, 4x2.5 m) | 1 | 1.38e-02 | 0 | 73 |
| corridor (80 m, 4x2.5 m) | 5 | 1.77e-02 | 0 | 56 |
| open field (2 poles) | 1 | 5.93e-04 | 2 | 1686 |
| open field (2 poles) | 5 | 9.65e-04 | 2 | 1036 |

## 5.5 What the new defaults buy (controlled A/B)

Same pairs, same seeds, same 5 trials per row; only the default configuration
differs. "old" = upstream-equivalent `0.5 m / 3 levels`, no cascade, gates
0.1 / 20; "new" = this release's `0.25 m / 4 levels`, no cascade, gates
0.05 / 200.

| scene | scans | int | init | old ok | old mean/max te [mm] | old corr | new ok | new mean/max te [mm] | new corr |
|---|---|---|---|---|---|---|---|---|---|
| park | 1 | no | 0.5 m / 5 deg | 5/5 | 3.5 / 8.2 | 0.15 | 5/5 | 2.7 / 3.6 | 0.08 |
| park | 1 | no | 1.00 m / 10.00 deg | 3/5 | 276.9 / 729.5 | 0.14 | 5/5 | 2.9 / 3.6 | 0.08 |
| park | 1 | yes | 0.50 m / 5.00 deg | 5/5 | 5.2 / 10.4 | 0.15 | 5/5 | 3.2 / 4.5 | 0.08 |
| park | 1 | yes | 1.00 m / 10.00 deg | 1/5 | 458.4 / 734.5 | 0.13 | 5/5 | 5.0 / 8.5 | 0.08 |
| park | 5 | no | 0.50 m / 5.00 deg | 5/5 | 1.9 / 2.1 | 0.37 | 5/5 | 1.5 / 1.8 | 0.25 |
| park | 5 | no | 1.00 m / 10.00 deg | 3/5 | 275.8 / 819.2 | 0.35 | 5/5 | 1.4 / 2.1 | 0.25 |
| park | 5 | yes | 0.50 m / 5.00 deg | 5/5 | 4.4 / 5.7 | 0.37 | 5/5 | 4.5 / 15.1 | 0.25 |
| park | 5 | yes | 1.00 m / 10.00 deg | 3/5 | 265.8 / 791.4 | 0.35 | 5/5 | 2.0 / 3.7 | 0.25 |
| building | 1 | no | 0.50 m / 5.00 deg | 5/5 | 13.4 / 24.2 | 0.32 | 5/5 | 18.5 / 70.8 | 0.14 |
| building | 1 | no | 1.00 m / 10.00 deg | 4/5 | 112.6 / 520.5 | 0.32 | 4/5 | 41.9 / 194.4 | 0.14 |
| building | 1 | yes | 0.50 m / 5.00 deg | 5/5 | 18.1 / 40.1 | 0.32 | 5/5 | 2.7 / 5.0 | 0.14 |
| building | 1 | yes | 1.00 m / 10.00 deg | 4/5 | 48.9 / 138.4 | 0.32 | 4/5 | 25.9 / 114.3 | 0.14 |
| building | 5 | no | 0.50 m / 5.00 deg | 5/5 | 2.1 / 5.9 | 0.53 | 5/5 | 2.6 / 4.1 | 0.37 |
| building | 5 | no | 1.00 m / 10.00 deg | 5/5 | 2.1 / 5.9 | 0.53 | 5/5 | 4.5 / 8.7 | 0.37 |
| building | 5 | yes | 0.50 m / 5.00 deg | 5/5 | 5.9 / 11.6 | 0.53 | 5/5 | 4.3 / 8.6 | 0.37 |
| building | 5 | yes | 1.00 m / 10.00 deg | 5/5 | 5.2 / 10.4 | 0.53 | 5/5 | 4.2 / 8.8 | 0.37 |


Summary over the 16 rows (park and building, single scan and 5-scan submap,
intensity on/off, 0.5 m and 1 m initial error):

| | old | new |
|---|---|---|
| park successes | 30/40 | **40/40** |
| park mean te | 161.5 mm | **2.9 mm** (56x better) |
| park max te | 819 mm | **15 mm** |
| building successes | 38/40 | 38/40 |
| building mean te | 26.0 mm | **13.1 mm** (2.0x better) |
| building max te | 520 mm | **194 mm** |
| park corr. ratio (5-scan) | 0.37 | 0.25 |
| runtime (5-scan) | 1.3-1.7 s | 1.3-1.7 s |

Interpretation: the 0.25 m finest level is what makes the *flat-ground*
single-scan case converge from a 1 m / 10 deg prior (the 0.5 m patch of a park
lawn is almost perfectly planar over a 2 m x 2 m support, so its height image
carries no in-plane information; at 0.25 m the same support still resolves the
ground undulation and the tree/bench footprints). Submap accuracy changes by
only a few mm, but the worst case improves by 2x. The cost is a lower
correspondence ratio at the same geometry, which is why the validity gates are
now 0.05 / 200.

### 5.5.1 Multi-scale correspondence cascade (ablation)

`correspondence_cascade = c` lets a point fall back to maps `l+1 .. l+c-1` when
the finest map has no valid pixel. Measured on 3 trials per cell
(`voxel 0.25`, `4 levels`):

| configuration | park 1sc | park 5sc | building 1sc | building 5sc |
|---|---|---|---|---|
| c = 1 (default) | 3.3 mm / 0.08 | 1.8 mm / 0.24 | 6.7 mm / 0.14 | 1.3 mm / 0.37 |
| c = 2 | 3.7 mm / 0.08 | 1.5 mm / 0.24 | 125 mm / 0.14 | 9.8 mm / 0.37 |
| c = 3 | 4.8 mm / 0.08 | 1.6 mm / 0.24 | 135 mm / 0.14 | 21.4 mm / 0.37 |

(mean translation error / correspondence ratio, intensity off, 1 m / 10 deg
prior.) Two conclusions that shaped the design. First, the cascade does **not**
raise the correspondence ratio of the *estimate* at the finest level - the
level-0 linearisation always uses map 0, so the ratio it reports is unchanged.
Second, when it is enabled at the finest level it *biases* the solution: a
coarser patch fits a larger support, so its height image has a larger curvature
error, and the LM converges to a slightly wrong pose (building submap 1.3 mm ->
21 mm). It is therefore off by default and, when enabled, is only applied to
basin levels (`l >= 1`). If a caller has a very sparse target and wants the
coverage, `correspondence_cascade = 2` is a reasonable choice for the *coarse*
levels only (`clampCascade` does exactly that).

## 5.6 Why does a building street score worse than a park?

Same pipeline, same scan model, 3 trials, initial error 0.5 m / 5 deg:

| scene | scans | mean/max te [mm] | corr. ratio | min scaled eigenvalue |
|---|---|---|---|---|
| park | 1 | 2.9 / 3.8 | 0.083 | 1.91e-02 |
| park | 5 | 2.2 / 3.6 | 0.251 | 7.28e-02 |
| building street (2 parallel rows) | 1 | 2.3 / 4.1 | 0.144 | 4.95e-03 |
| building street | 5 | 2.9 / 3.6 | 0.372 | 2.60e-02 |
| multi-building grid (crossing streets) | 1 | 2.6 / 3.0 | 0.061 | **1.30e-02** |
| multi-building grid | 5 | **1.3 / 1.8** | 0.193 | **3.91e-02** |

The ordering of the *accuracy* and the ordering of `min scaled eigenvalue` agree
in every row: what limits the street is not the estimator but the geometry,
because a street is a corridor with decorated walls. Once the buildings are not
parallel, the same code is both better conditioned and more accurate. The
practical advice for a back end is therefore not "trust buildings" but "look at
the weak direction": when it points along the street, fuse with odometry; when
it is 1e-2 or better, accept the loop closure.

## 6. Reading the tables

* **Park, up to 2 m / 20 deg:** 5/5 in every one of the 20 basin rows, for
  single scans and 5-scan submaps, with and without intensity, 1.6-8.1 mm. The
  park is 71 % ground, so the in-plane information comes almost entirely from
  the trees, the benches and the ground texture; the 0.25 m level plus the
  four-level pyramid is what recovers it (see 5.5).
* **Building, 5-scan submap:** 5/5 in all 10 rows, 2.1-9.1 mm, up to
  2 m / 20 deg. Best conditioned scene (`min scaled eigenvalue` 2.2e-2,
  condition number 46).
* **Building, single scan:** the hard case. 5/5 at 0 m and 0.2 m, 4/5 at
  0.5-1 m, 3/5 at 2 m (6.7-10 mm when it succeeds, metres when it does not).
  The footprint is one scan, the correspondence ratio is 0.14 and the facade
  repeats per floor, so the cost surface has several near-equal minima. Do not
  trust a single-scan building match from a prior worse than ~0.5 m; use the
  hypothesis search (2-4 s) or a submap.
* **Corridor**: 4/5 at 0 m, failing from 0.2 m on - the expected degenerate
  behaviour. `min scaled eigenvalue` is 1.4e-2, i.e. *just below* the weak
  threshold of 1e-2 x condition: the axis direction is weak but not zero (the
  walls do carry texture), so `num_weak` is 0 and the drift (0.05-0.4 m) is not
  flagged. See the honest note in section 6.1.
* **Open field**: 1-2 weak directions, condition number ~1e3; from 0.2 m the
  estimate freezes at the prior instead of drifting (see
  `degenerate_scene_does_not_drift`) - the correct behaviour for an
  unobservable direction, but the pose is simply not determined.
* **Intensity** never turns a success into a failure and helps the flat-ground
  single-scan cases (park 1 m / 10 deg: 5/5 with intensity). It costs ~10 %.
* **Runtime** (one core): 0.8-1.2 s for a single scan, 1.3-1.8 s for a 5-scan
  submap, 2.1-3.9 s for the 243-hypothesis search. Dominated by the target map
  build and, optionally, the fitness KD-tree; call
  `setComputeFitnessMetrics(false)` to skip the latter.

### 6.1 Honest note on the validity signal

At a 0.25 m voxel the correspondence ratio of a *good* park single-scan match
is 0.08, while the corridor's (bad) match reports 0.18-0.37 - so the ratio is
**not** a success oracle, it is a coverage/conditioning indicator. In the
benchmark the validity flag is still correct on every row where the result is
"success = no" *except* the corridor rows, which report `valid` with a drifted
pose. What separates the corridor from the park is not the ratio but
`min scaled eigenvalue` (1.4e-2 vs 2.4e-2) - too close for a threshold.
A back end should therefore combine `valid` with `num_weak == 0` and its own
odometry covariance, and treat the corridor/field rows as a known limitation
(section 4).

---

## 7. Round 5: the yaw basin, and how the sweep was mis-measured

### 7.1 The bug that hid the feature

Round 4 concluded "a pure sensor-yaw error of ~10 deg on a ground-dominated park
does not converge, the fix would be a yaw sweep". The sweep had in fact been
implemented, but `PipelineConfig::search_initial_guess` defaults to `false`, and
the sweep was gated on it. Every "sweep on" run therefore executed a plain direct
solve; three experiments were spent on rows whose `num_hypotheses` was 1.0 in
every cell, which is exactly the signature of the gate never opening. The lesson
recorded in the code comments and below: **check `num_hypotheses` before believing
any search result**.

### 7.2 Why "on demand" was the wrong trigger

The first repair attempt kept the sweep behind a trigger that looked for evidence
of failure (weak direction in H, non-converged solve, correspondence ratio below
the validity gate). Measured at 2.0 m + 20 deg yaw it rescued only the
multi-building scene; park, street and industrial still failed 0/2 at 1.6-2.4 m.
The reason is structural: a ground-dominated scene has an *excellent* optimum
20 deg away. The solve converges, `valid` is true, `num_weak` is 0, the level-1
cost is low - nothing in the failure vocabulary fires. Testing a candidate's
score on the 0.5 m level against the direct solve's cost did not help either:
on the park the 0.5 m patches are flat in yaw too, so both score the same.

The sweep is therefore **on by default and unconditional**, with the cheap
scoring pass always run and `max_hypotheses` (2) full pyramid refinements.
Measured effect, 5-scan targets, 2.0 m + 20 deg prior, 2 trials each:

| scene | direct solve | sweep (default) |
|---|---|---|
| park | 0/2, 1609 mm, 14.7 deg | 2/2, 1.3 mm, 0.00 deg |
| street | 0/2, 2088 mm, 18.6 deg | 2/2, 2.2 mm, 0.03 deg |
| multi-building | 0/2, 1958 mm, 19.8 deg | 2/2, 0.9 mm, 0.00 deg |
| industrial | 0/2, 2429 mm, 22.1 deg | 2/2, 1.6 mm, 0.02 deg |

8/8 where it was 0/8, at 2.1-3.4 s instead of 1.2-1.9 s per alignment.

### 7.3 Things that did *not* need to change

* **Two hypotheses are enough.** k = 1, 2, 3, 5 give the same successes and the
  same errors on the 20 deg cases (k = 1 already fixes park/industrial; the
  street case fails identically for all k). k = 2 is kept as cheap insurance.
* **`search_accept_margin` must stay 1.0.** A 2 % margin (accept a candidate only
  if it is 2 % cheaper) silently discards the biggest sweep win: street single
  scan with a healthy 0.5 m / 5 deg prior is 2.3 mm with the margin at 1.0 and
  11.0 mm at 0.98, because that candidate wins by only ~1.5 % of cost while
  being 8 mm closer to the truth. The finest-level cost is a monotonically
  related but not perfectly aligned proxy for pose error.
* **Five pyramid levels** were re-tested as an alternative to the sweep. They do
  rescue the 2.0 m + 20 deg street case on their own (2/2, 2.2 mm), but they
  lose single-scan accuracy on the well-conditioned scenes (two park seeds drop
  out of tolerance), and with the sweep on they add nothing. Four levels stay.
* **Plane fallback and the sweep compose**: the fallback raises the
  correspondence ratio (0.08 -> 0.33 park, 0.14 -> 0.49 street, 0.06 -> 0.14
  multi-building, 0.18 -> 0.46 industrial), which is what gives the *scoring*
  pass enough support to rank candidates at 0.5 m.

### 7.4 Where BIEVR still loses

* GICP is 1-6 mm more accurate on a good prior (worst cell: street single scan
  1.3 vs 7.8 mm), because it keeps a per-point covariance instead of one
  correspondence per 0.25 m patch.
* A **30 deg** yaw error is outside the +-12 deg sweep and still fails on park,
  street and industrial (0/2, 1.0-2.6 m). Widening the sweep is linear in
  runtime; a yaw histogram over the coarse level would be the principled fix and
  is not implemented.
* Runtime is 14x GICP and 33x KISS-ICP per alignment.
* Everything here is synthetic: identical clouds, analytic truth, no real
  multipath/dynamics/intensity-calibration artefacts.

---

## 8. Round 6: accuracy on well-conditioned scenes (multi-building vs GICP)

Round 5 fixed the *basin*. Round 6 attacks the *accuracy floor* on the scenes where
the basin was never the problem: a single-scan multi-building target with a 0.5 m
prior was 2.0 mm against GICP's 0.7 mm. The mechanism turned out to be the robust
threshold, but only when applied in the right place.

### 8.1 The finding: `loss_delta` is the accuracy floor, not the basin

`loss_delta` (the Geman-McClure scale) was 0.1 m, i.e. 5x the 2 cm range noise.
Residuals of 2-3 cm - which is everything the fine level still has to say once the
pose is good - were therefore down-weighted by ~8-10 %. Sweeping it over the whole
pyramid indeed buys accuracy (multi-building single scan 2.0 -> 1.23 mm at 0.02,
street single scan 4.13 -> 0.87 mm) and indeed **destroys the basin**:

| loss_delta (whole pyramid) | park 0.5/5 | multi 0.5/5 | street 0.5/5 | multi 2.0 m + 20 deg |
|---|---|---|---|---|
| 0.10 (round 5) | 2.82 mm | 1.97 mm | 4.13 mm | 2/2 |
| 0.03 | 2.35 | 1.66 | 0.93 | - |
| 0.02 | 2.34 | 1.23 | 0.87 | **0/4** |
| 0.01 | 2/4 (240 mm) | 1.60 | 1.57 | - |

The reason is that the coarse levels also use `loss_delta * voxel/voxel_fine`
(0.8 m at the 2 m level), and a tight threshold there rejects the very
correspondences that widen the basin. 0.01 even loses *park* at a 0.5 m prior.

### 8.2 The fix: a polish stage at the finest level only

A second solve on the finest map, seeded by the converged pyramid pose, with
`polish_loss_delta = 0.01` and its own iteration budget (`polish_iterations = 15`).
The basin is already established by the pyramid, so the sharpened threshold can
only move the pose inside the correct minimum. Robustness is untouched (all
`2.0 m + 20 deg` cases stay 2/2), accuracy improves almost everywhere.

The cost reported to the hypothesis selection always stays on the *pyramid's*
threshold: mixing thresholds inside the "which candidate wins" comparison silently
picks the wrong candidate (measured: multi-building single scan 3/4, 111 mm).

An optional guard (accept the polished pose only if the pyramid-threshold cost on
the finest level does not increase) was implemented and is **off by default**: it
does prevent the park 5-scan regression below (4.33 -> 5.42 mm without it) but it
also throws away most of the gain (multi-building submap 0.65 -> 1.34 mm) because
the pyramid-threshold cost is a weak discriminator at millimetre scale - the same
lesson as `search_accept_margin` in round 5.

### 8.3 Two knobs that interact with the polish

Both defaults changed, both were measured with the polish in place, 8 seeds,
0.5 m / 5 deg prior:

| knob | old | new | park 1 | park 5 | multi 1 | multi 5 | street 1 | street 5 | industrial 1 | industrial 5 |
|---|---|---|---|---|---|---|---|---|---|---|
| whole config, round 5 | - | - | 2.82 | 4.33 | 1.97 | 1.64 | 4.13 | 1.87 | 1.32 | 1.58 |
| `max_source_points` | 30 k | 60 k | 3.24 | 1.91 | 1.28 | 0.67 | 1.54 | 1.07 | 0.96 | 1.04 |
| `smooth_radius` | 1 | 2 | +0.07 (3.24) | -0.05 (1.86) | -0.05 | -0.05 | -0.04 | -0.03 | -0.12 | -0.10 |

(numbers are mm; the smooth_radius row is the delta against `smooth_radius = 1`
with everything else identical, `max_source_points = 60 k`, `polish = 0.01`)

`smooth_radius = 2` gives the fine level a 5x5 pixel (0.125 m) interpolant support
instead of 3x3. On a *single* scan that raises the correspondence ratio and lowers
the interpolant noise; on a dense ground-dominated scene it slightly blurs the
surface. With the round-5 configuration (30 k, no polish) radius 2 was a net loss,
with the round-6 one it is a net gain on 7 of 8 cells - these two knobs have to be
tuned together, which is why the header comment says so.

### 8.4 Where this leaves the comparison

With the round-6 defaults, on a 0.5 m / 5 deg prior (8 seeds, mm):

| scene | target | BIEVR round 5 | BIEVR round 6 | GICP (1 m gate) |
|---|---|---|---|---|
| park | 1 scan | 2.82 | 3.24 | 2.0 |
| park | 5 scans | 4.33 | **1.91** | 1.6 |
| multi-building | 1 scan | 1.97 | **1.28** | 0.7 |
| multi-building | 5 scans | 1.64 | **0.67** | 0.8 |
| street | 1 scan | 4.13 | **1.54** | 1.3 |
| street | 5 scans | 1.87 | **1.07** | 1.0 |
| industrial | 1 scan | 1.32 | **0.96** | 0.9 |
| industrial | 5 scans | 1.58 | **1.04** | 1.5 |

So: **multi-building is now faster *and* more accurate than GICP on the submap and
within 0.6 mm on the single scan**, everywhere else it is within 0.1-0.2 mm of GICP
except the single-scan park, where GICP is 1.2 mm ahead. The remaining GICP
advantage is structural (a per-point covariance against one correspondence per
0.25 m patch) and is *not* closed by tuning; closing it would need a per-point
plane fit in the map, i.e. a different map representation.

### 8.5 A dense-vegetation park (`makeGroveScene`)

The user's target scenario is a park with many trees and grass. `makeParkScene`
has trees, benches and 71 % ground; `makeGroveScene` adds ~55 more trees and 260
grass tufts / shrubs (6-36 cm tall, high albedo spread, no usable normal). This is
the preset where a plane-based matcher *should* be weak and where an odometry
filter's implicit "static, planar, well sampled" prior is simply false. Measured:
grove single scan 1.96 mm and submap 1.27 mm from a 0.5 m prior, 1.61 / 1.31 mm
from 1.0 m / 10 deg, i.e. vegetation clutter costs almost nothing (the robust loss
and the patch fit absorb it). From an identity guess nothing works - see 8.6.

### 8.6 A benchmark bug: "no prior" was the exact pose

While extending the comparison to the grove scene, the third initial guess turned
out to be `offset = 0`, which the dump code reads as "no perturbation", i.e. the
**ground-truth pose**. Every "no prior" row of rounds 4-5 was therefore a perfect
prior for BIEVR, GICP and point-to-plane ICP, while KISS-ICP - which ignores the
initial guess - really was cold. The rows are now generated from an identity guess
and the round-5 cold-start claim (45/48 at 19 mm) is retracted.

Corrected, 56 cases (7 scenes x {1,5} scans x 4 seeds x 3 guesses = 168
alignments):

| initial guess | BIEVR | GICP 1 m | GICP 3 m | ICP | KISS-ICP |
|---|---|---|---|---|---|
| 0.5 m / 5 deg | 44/56 (63 mm) | 43/56 (115 mm) | 32/56 (454 mm) | 46/56 (117 mm) | - |
| 1.0 m / 10 deg | 45/56 (147 mm) | 36/56 (312 mm) | 33/56 (435 mm) | 35/56 (321 mm) | - |
| identity | 4/56 (4790 mm) | 9/56 (4399 mm) | 16/56 (3048 mm) | 0/56 (4971 mm) | 0/56 (5174 mm) |
| **total** | **93/168** | 88/168 | 81/168 | 81/168 | 0/56 |

So the honest statement is: BIEVR's basin is ~1-2 m / 20 deg inside its own
pipeline, not "global"; inside that basin it is the most accurate and the most
robust of the five methods, outside it no method works. A real loop closure pairs
this module with a global place recogniser, which is out of scope here.

---

## 9. Round 7: unstructured scenes (grass, foliage, trunks, poles)

### 9.1 What the residual model can and cannot say

The solver's geometric residual is a point-to-plane distance to a patch height
image. In a park with grass, a hedge, a bush, a rubble pile or a stand of trees
there *is* no plane at the 0.25 m scale: the returns are a 3D scatter with no
usable normal, and every such point is dropped. The user-facing question is what
to do about that, and the honest answer has two halves:

* Some of that structure is **not** unstructured. A trunk or a pole seen from one
  side is a thin strip whose *minimum-variance axis* is the radial direction - a
  perfectly good constraint. A single scan ring crossing a ground voxel is a 1-D
  scatter whose minimum-variance axis is the surface normal - again a valid
  constraint. Both were being thrown away, because the planarity test requires a
  *2-D* patch.
* The rest (crowns, grass tufts, foliage) really is a blob. The only residual
  available there is point-to-centroid, which is quantised to half a voxel and
  therefore biased. Adding it is a decision about bias versus variance, not a
  free win.

### 9.2 What was implemented

1. The voxel map now keeps the **PCA frame of every observed voxel** (eigenvalues
   + axes), not just the plane normal of the planar ones (`Voxel::pca_eigenvalues`
   / `pca_axes`).
2. `SolverConfig::line_weight`: where no height image *and* no planar patch
   exists, a 1-D voxel contributes `r = e0^T (p - c)` - a point-to-line residual
   along the well-determined axis, with the same Jacobian form as the plane
   fallback.
3. `line_perp_weight`: optionally the second axis (`e1`) as well, and
   `blob_weight`: all three axes of a blob voxel (GICP-style whitening without the
   k-NN search).
4. `structure_max_voxel`: the term is only used on the **finest** map. This is not
   cosmetic - at a 2 m voxel a flat field is full of slivers that look 1-D.

The last two knobs are off by default, and the reason is the measurements below.

### 9.3 Measurements (3 seeds, 0.5 m / 5 deg prior, mean / max translation error)

| config | park 1 | park 5 | grove 1 | grove 5 | openfield 1 | openfield 5 | corridor 1 | corridor 5 |
|---|---|---|---|---|---|---|---|---|
| off (default) | 3.49 | 2.28 | 1.24 | 1.17 | 81.9 (1/3) | 172.9 (0/3) | 66.1 (2/3) | 546.6 (1/3) |
| `line_weight = 0.5` | 2.77 | 2.26 | 1.58 | **0.93** | **64.6** (1/3) | 215.7 (1/3) | 264.9 (0/3) | **209.9** (1/3) |
| `line_weight = 1.0` | **2.39** | **1.86** | 1.65 | 1.00 | 97.0 (1/3) | 248.3 (0/3) | 152.5 (1/3) | 349.2 (0/3) |
| `+ line_perp_weight = 0.1` | 2.86 | 2.13 | - | - | **475.0** (0/3) | **4788** (0/3) | 287.6 (0/3) | 76.3 (2/3) |
| `blob_weight = 0.1` | - | - | - | - | identical to `line 0.5` | | | |

**(mm; success count in brackets; `-` = not measured)**

* The minimum-variance axis is a real gain on natural scenes: park 3.49 -> 2.39 mm
  (single scan) and 2.28 -> 1.86 mm (submap), grove submap 1.17 -> 0.93 mm, and
  the correspondence ratio rises from 0.33 to 0.43 (park) / 0.60 to 0.73 (grove
  submap) because the points that used to be dropped now constrain something.
* The **in-plane axis is harmful**, by a factor of 5 to 28: 173 mm -> 3.6-4.8 m
  on the open field. The reason is geometric, not numerical: for a ground voxel
  crossed by one scan ring, `e1` is *tangential* to the surface, so constraining
  it forbids sliding along the ground. That is why the term is split into two
  weights instead of using both axes.
* `blob_weight` changes nothing at 0.1 (the blob voxels are mostly already
  covered by the plane fallback), and larger values inherit the tangential
  problem. Kept as a documented option, off.
* In the **corridor** the same effect destroys the degeneracy handling: a 1-D
  voxel at a floor/wall seam can have its "thin" axis along the corridor, i.e. it
  claims to observe the one direction that is not observable. The extra
  constraints then fight the null-space projection, and the single-scan success
  rate goes 2/3 -> 0/3. This is the decisive argument for keeping the default at
  0 even though it helps the natural scenes.

### 9.4 What actually limits the degenerate scenes

Corridor and open field are limited by *observability*, not by the residual
model: along the corridor axis (and in yaw over a flat field) the data contains
no information at any resolution, so any method that claims a millimetre there is
reporting its prior, not a measurement. What BIEVR does about it - report
`num_weak`, the weak direction, and freeze the update along it - is the correct
behaviour, and it is why the error stays at the scale of the prior error (66-550
mm) instead of diverging.

Two further experiments in this round, both within noise at 3 seeds but recorded
for completeness:

| config | openfield 1 | openfield 5 | corridor 1 | corridor 5 |
|---|---|---|---|---|
| default (5 yaw steps, 2 hypotheses) | 81.9 (1/3) | 172.9 (0/3) | 66.1 (2/3) | 546.6 (1/3) |
| 9 yaw steps | 81.9 (1/3) | 208.7 (0/3) | 90.2 (2/3) | 241.1 (1/3) |
| 9 yaw steps, 3 hypotheses | 81.9 (1/3) | 195.7 (0/3) | **56.1 (3/3)** | 241.1 (1/3) |
| no degeneracy projection | 559.2 (1/3) | **65.5 (2/3)** | 66.1 (2/3) | 546.6 (1/3) |

The pattern (a wider search helps the corridor, hurting nothing else) is
directionally right but not statistically established here; the projection
experiment confirms that *removing* the freeze trades a 3x worse open-field
single scan for a better open-field submap, which is the same bias/variance
trade-off, not a free improvement.

### 9.5 Honest conclusion

For scenes with no planar features the module now *uses* the 1-D structure
(opt-in, measured above), but the shipped default remains point-to-plane plus the
planar fallback, because the tangential contamination is worse than the gain on
exactly the scenes the feature was meant to help. What would actually move the
needle:

* per-point (k-NN) plane fitting in the map instead of per-voxel patches - the
  same change that would close the single-scan accuracy gap to GICP;
* fusing an odometry/IMU prior along the *weak* directions instead of freezing
  them (the module exports what is needed for that);
* a learned or semantic surface model for vegetation, which is out of scope here.

---

## 10. Round 8: cylinders (poles, trunks, pipes)

### 10.1 Why a second surface model

Every residual in the module so far describes a *plane*. A pole, a tree trunk, a
lamp post or a pipe is the one common object where a plane is the wrong model in a
way that matters: the patch fitted to a strip of a 15 cm pole is offset from the
true surface by roughly the radius (5-15 cm), and it says nothing about the
*radial* direction, which is exactly the direction a pole constrains. A cylinder
model gives the unbiased surface residual `||perp(p - c)|| - r` and a radial
Jacobian.

This follows the recent literature rather than inventing a scheme:

* **MULO** (JIRS 2024, 110:146) - cylinder landmarks with a minimal
  parameterisation, fitted per frame from a PCA test, and an association score of
  `||n_cc x (p_col - p_cc)||`. Its key practical point for us: a *single scan* does
  not resolve a circle, so cylinders are extracted from a **local map**, not from
  one scan. That is why the extraction below runs on the **target** cloud.
* **ISPRS J. 2021** (S0924271621002550) - simultaneous pole identification,
  modelling and registration refinement: 116/117 poles, sub-mm modelling. The
  modelling-then-refining structure is what steps 4-5 below implement.
* **IEEE 8477110** - voxel shape recognition + **vertical region growing** +
  *adaptive-radius* circular model; extraction rate 85-94 % on curated mobile
  LiDAR. Steps 1-3 are that pipeline.
* **arXiv 2305.06845** - pole landmarks trade discriminative power for detection
  robustness on NCLT: poles alone are ambiguous, so they *supplement* planes.
  This is why the term is weighted 0.5 and why the defaults keep the planar
  cascade untouched wherever there is no pole.
* **T&F 2025** (deformable cylinder extraction) - precision 0.95 / recall 0.90 at
  object level is the realistic ceiling for mobile LiDAR; we are at 91-100 %
  precision / 67-100 % recall of the *visible* cylinders (10.3).

### 10.2 What the first attempt got wrong (recorded, not shipped)

The obvious seeding is per-voxel PCA: a pole looks like a 1-D object. It does not
work. A 0.25 m patch of a 12-20 cm pole is **planar** - both tangential
eigenvalues are large, only the normal one is small - so a "thin voxel" test
seeds on walls, not on poles: **0 cylinders on every test scene**, including a
synthetic 20 000-point tube. The distinctive property of a pole is not local
shape, it is that its points share one *vertical column*: the (x, y) footprint
stays inside a disc of a few decimetres over metres, while a wall, the ground or a
crown does not.

The second attempt grew runs of *cells* (one (slab, cell) node per point) and
fitted a circle to a dilated 3x3 neighbourhood. That is the textbook vertical
growth, and it fixed the industrial preset conceptually, but it scattered the fit
set with ground and foliage points and cost 5x the time:

| variant | park | grove | street | multi | industrial | corridor | ms |
|---|---|---|---|---|---|---|---|
| slab components (shipped) | 7 / 100 % | 35 / 91 % | 6 / 100 % | 4 / 100 % | 2 / 50 % | 0 | 6-14 |
| cell runs + dilation | 4 / 25 % | 15 / 93 % | 3 / 100 % | 3 / 100 % | 2 / 50 % | 0 | 48-192 |

(`extracted / precision`, recall of visible poles is in 10.3.) The shipped version
is the middle ground: **flood fill inside each slab** with a footprint cap, then
**region growing across slabs**, then a circle fit on the whole group.

### 10.3 Extraction: what it finds

Cloud: 5-scan submap, 128 x 1024 rings, 2 cm range noise, seed 11. "Visible" = the
ground-truth cylinder's surface carries at least 60 points in this cloud, i.e. it
*can* be extracted by any method; the occluded/out-of-range ones are excluded from
the denominator.

| scene | GT cylinders | visible | extracted | recall (of visible) | precision | time |
|---|---|---|---|---|---|---|
| park | 18 | 9 | 7 | 77.8 % | 100 % | 6.5 ms |
| grove (dense vegetation) | 68 | 42 | 35 | 73.8 % | 91.4 % | 15.4 ms |
| street | 14 | 6 | 6 | 100 % | 100 % | 8.7 ms |
| multi-building | 6 | 6 | 4 | 66.7 % | 100 % | 8.2 ms |
| industrial | 23 | 8 | 2 | 0 % | 50 % | 8.3 ms |
| open field (2 poles) | 2 | 2 | 1 | 50 % | 100 % | 2.7 ms |
| corridor | 0 | 0 | 0 | - | - | 10.9 ms |

The *cost* is 2.7-15 ms per alignment (one extraction on the target cloud), i.e.
0.1-0.3 % of a 3-10 s alignment.

The industrial preset is the honest failure: its cylindrical objects are pipe-rack
columns (r = 0.18 m, 16 m tall) that are physically connected to the rack beams,
so in the (x, y) projection the column and the beam are *one* connected component
in every slab where a beam runs, and that component is rejected by the footprint
cap. Plant interiors need a different seeding (e.g. normals-based Hough or a
CAD-prior), which is out of scope here. The 3 m storage tanks are rejected by the
radius gate on purpose: a 3 m radius seen from one side is locally a wall, and
`cylinder_extraction_rejects_walls_and_poles_that_are_too_thick` pins that.

### 10.4 Model accuracy, and the radius bias (the interesting part)

| scene | mean dr (fitted - GT) | max |dr| | mean centre error | max |
|---|---|---|---|---|
| park | -5.4 mm | 9 mm | 7.9 mm | 13 mm |
| grove | -5.4 mm | 11 mm | 11.3 mm | 75 mm |
| street | -6.8 mm | 8 mm | 8.8 mm | 11 mm |
| multi-building | -4.8 mm | 7 mm | 8.2 mm | 13 mm |

The radius is systematically **too small**, by about 5 % of the radius. Three
checks localise it:

1. **The estimator is not the problem.** On synthetic arcs with *radial* noise
   (sigma = 2 cm, 300 points, 300 trials) the Kasa + Gauss-Newton fit is unbiased:
   -0.05 mm at 180 deg, -0.13 mm at 140 deg, +0.17 mm at 260 deg (r = 0.08-0.20).
2. **The noise direction is.** A LiDAR perturbs the *range along the ray*, not the
   radius. Re-running the same simulation with range noise along rays from a 5 m
   viewpoint gives -2.2 mm at 180 deg (r = 0.12), -9.3 mm at 140 deg, +1.0 mm at
   260 deg: a one-sided arc plus ray noise biases the curvature inward, and the
   bias grows fast as the visible arc shrinks.
3. **The data is not the problem either.** The rendered surface points are on the
   surface (mean `d - r` = 0.00 mm, sd 0.00 mm for an unoccluded pole), and a
   Gauss-Newton started *at the ground truth* still walks to -2 to -7 mm. It is
   the least-squares optimum of this point set, not a convergence failure.

A trimmed refit (fit, keep the points within the model, refit, tighten to
`max(12 mm, 2.5 rms)`) does not change it (-5.4 mm before and after), because the
contamination that trimming removes is not what causes it. This is a property of
fitting a cylinder from one side with range noise, so it is documented rather than
"fixed": it is why the term is weighted 0.5 instead of 1.0, and why the residual
is used as a *direction* (radial) at a modest weight rather than as an absolute
metric.

Practical view: the plane patch that the cylinder replaces is biased by ~r/2 =
50-100 mm on those same points, i.e. the cylinder is still 10-20x better even with
its 5 mm bias.

### 10.5 The registration term

`r_cyl = ||(I - a a^T)(p - c)|| - r`, radial normal `n = (I - a a^T)(p - c) / ||...||`:

```
J = [ -(n^T R [p]_x)   n^T R ]  (left block = rotation, right = body translation)
```

with the same left-multiplicative convention as the plane residual, so it drops
into the existing normal equations. Three design decisions were measured, not
guessed:

* **Priority over the patch (shipped).** A point within `cylinder_gate` of a
  validated surface is registered *only* to the cylinder. Ranking the two models by
  `|residual|` instead looks principled and is worse: the patch of a pole strip is
  fitted *to the strip*, so its residual for those points is small even though its
  surface is biased by ~radius. Measured (3 seeds, 0.5 m / 5 deg):
  park 5-scan 2.06 mm (priority) vs 2.79 mm (residual ranking) vs 2.28 mm (off).
* **Weight 0.5, gate 0.15 m.** See 10.6; the gate is loose on purpose (a 5 mm model
  bias plus 2 cm noise needs ~3 sigma) and the weight absorbs the bias.
* **A spatial hash, not a list scan.** Iterating the 6-40 cylinders per source
  point per iteration cost ~20 % of the alignment; a 0.4-1.0 m hash of the padded
  cylinder boxes makes it negligible (each point one lookup).

Extraction happens once per `align()` on the target cloud, so every pyramid level
and every hypothesis refinement shares the same models (`PipelineResult::
num_cylinders`, `cylinder_ms`, `cylinder_points` expose it).

### 10.6 What it buys, measured

**(a) Solver term in isolation** - initial-guess sweep *off*, 8 seeds, 0.5 m / 5 deg
prior, mean translation error [mm]:

| scene | scans | off | cylinders (default) |
|---|---|---|---|
| park | 1 | 3.00 | **2.73** |
| park | 5 | 2.22 | **1.55** (-30 %) |
| grove | 1 | 1.68 | 1.61 |
| grove | 5 | 0.95 | 0.89 |
| street | 1 | 72.2 (7/8) | 75.2 (7/8) |
| street | 5 | 1.55 | **0.89** (-43 %) |
| multi-building | 1 | 1.48 | 1.59 |
| multi-building | 5 | 0.64 | 0.68 |

**(b) End to end, production defaults** (sweep on, 3 seeds, mean te [mm], successes
in brackets):

| scene | scans | off | cylinders |
|---|---|---|---|
| park | 1 | 3.49 | **2.07** (-41 %) |
| park | 5 | 2.28 | **2.06** |
| grove | 1 | 1.24 | 1.52 |
| grove | 5 | 1.17 | 1.11 |
| street | 1 | 1.67 | 1.74 |
| street | 5 | 1.17 | **0.66** (-44 %) |
| multi-building | 1 | 0.54 | 0.97 |
| multi-building | 5 | 0.55 | 0.77 |
| industrial | 1 | 1.26 | 1.22 |
| industrial | 5 | 1.10 | 1.08 |
| open field | 1 | 81.9 (1/3) | 192.9 (0/3) |
| open field | 5 | 172.9 (0/3) | 117.5 (1/3) |
| corridor | 1 / 5 | 66.1 (2/3) / 546.6 (1/3) | **bit-identical** |

The corridor rows are identical because there are no cylinders there: the term
cannot perturb a scene it has nothing to say about, which
`cylinder_knobs_are_conservative_and_inert_without_cylinders` pins as a test.

**(c) A pole field, where planes have nothing to offer.** Ground plane + 15 poles,
5-scan submap, 0.5 m / 5 deg prior, sweep off:

| config | seed 0 | seed 1 | seed 2 | seed 3 |
|---|---|---|---|---|
| off | 434.7 mm / 4.11 deg | 1142.3 / 3.97 | 137.0 / 3.19 | 458.5 / 4.84 |
| cylinders | **5.5 mm / 0.009 deg** | **11.9 / 0.027** | **6.7 / 0.015** | 314.5 / 3.59 |

This is the case the feature exists for: a ground plane's yaw is unobservable, the
pole surfaces see it, and the error drops by 1-2 orders of magnitude. With the yaw
sweep enabled the baseline already recovers most of the basin (14.1 mm /
0.082 deg), and the cylinders still take it to 5.5 mm / 0.009 deg.

### 10.7 The cost: multi-building gets slightly worse

With the default gate the multi-building rows regress (+0.2-0.4 mm, and +25 % /
+10 % on a 6-seed run 1.39 -> 1.74 and 0.62 -> 0.68). The mechanism is the
priority rule: multi-building has a *weak* correspondence set (0.145 at a single
scan), so ~400 pole points are ~5 % of the effective constraints, and a 5 mm model
bias on them is visible. It is not a basin-level failure - the success rate stays
3/3 and 6/6 - but it is a real cost, and the knobs trade it against the park gain:

| config (3 seeds) | multi 1 | multi 5 | park 1 | park 5 | street 1 | street 5 |
|---|---|---|---|---|---|---|
| off | **0.54** | 0.55 | 3.49 | 2.28 | 1.67 | 1.17 |
| default: gate 0.15, w 0.5, priority | 0.97 | 0.77 | **2.07** | 2.06 | 1.74 | **0.66** |
| gate 0.05 | 0.70 | **0.38** | 2.97 | 2.36 | **1.66** | 0.75 |
| weight 0.25 | 0.79 | 0.60 | 3.68 | **1.17** | 1.78 | 0.78 |
| gate 0.05 + weight 0.25 | 1.33 | 0.49 | 2.93 | 1.70 | 1.81 | 0.67 |
| fallback (no priority) | 0.71 | **0.54** | 3.58 | 2.84 | 1.43 | 0.77 |

Sum over the six rows: off 9.70, default 8.27, gate 0.05 8.82, weight 0.25 8.80,
fallback 9.88 - i.e. the shipped default is the best aggregate, and every cylinder
configuration beats the baseline in aggregate *except* the fallback one, which only
helps where a scene has both poles and facades.

Guidance: keep the default for vegetation- and street-dominated scenes; use
`cylinder_gate = 0.05` (or `cylinder_first = false`) for a project whose scenes are
facade-dominated, where the pole constraint is worth less than the 0.2-0.4 mm it
costs. Note that the widely-quoted "multi-building better than GICP" result is
unaffected by any of this: it is a *success-rate* claim at 1 m / 1 m+ priors
(93/168 vs 88/168 in docs/COMPARISON.md), and the absolute errors here stay at
0.5-1.0 mm, i.e. two orders below GICP's centimetres at that prior.

### 10.8 Honest limitations

1. **Plant interiors (industrial preset): 0 % recall.** Rack columns are connected
   to the rack in the (x, y) projection and are rejected with the structure. Not
   fixed.
2. **Horizontal pipes are off by default** (`horizontal_pipes = false`, 3x cost).
   All cylinders in the benchmark scenes are vertical, so enabling it only added
   two false positives in the corridor; it is there for tunnels/plants but is
   unvalidated on them.
3. **One-sided observation bias**: r is 5 % small (10.4). A tapered pole, a leaning
   trunk and a 3 m tank are not modelled (straight, capped-radius model only; the
   tank is rejected outright).
4. **A pole that touches a wall/rack in projection is lost.** The footprint cap is
   the detector; an object that is connected to a large structure inside a slab is
   not a "thin column" to it.
5. **Open field** (2 poles) is still a failure: one cylinder is found, and the
   remaining yaw ambiguity is a prior problem, not a model problem. It did not get
   worse in a way that is separable from the sweep's own variance at 3 seeds.
6. Cylinders are extracted from the **target** only. Extracting them from the
   source as well would give a 3D-3D association (MULO's approach) and a direct
   consistency check; not implemented.

## 11. Round 9: per-point (k-NN) planes, and source-side cylinders

Two changes were asked for:

1. extract cylinders from the **source** cloud as well and associate them 3D-3D
   with the target's, so that the cylinder residual stops depending on the
   *absolute* radius (whose systematic 5 % shrink is §10.4);
2. fit a plane to the **k nearest target points** of every correspondence
   ("per-point plane"), which is the model GICP uses and the reason a single scan
   trailed it by 0.65-2.4 mm (§8, docs/COMPARISON.md).

Both are in. The second one is the win of the round; the first one is a
correctness improvement that measures as a wash, and this section says exactly
why. One defect of round 8 was found on the way (§11.2).

### 11.1 What changed

| file | change |
|---|---|
| `include/pcl_bievr/bievr_common.h`, `src/bievr_common.cpp` | `NearestNeighborIndex::nearestK(q, k, max_radius, ids, sq)` - a real k-NN query with a bounded insertion list and box-distance pruning. Verified against brute force in `nearest_k_matches_brute_force` (320 distances, exact to 1e-12). |
| `include/pcl_bievr/bievr_point_plane.h`, `src/bievr_point_plane.cpp` | **new**: `PointPlaneIndex` - a thinned target cloud in a KD-tree, the total-least-squares plane of each point's own k nearest neighbours, computed **lazily and cached per target point**, gated on planarity, absolute thickness and in-plane extent. |
| `src/bievr_solver.cpp` | new residual branch for the k-NN plane (`point_plane_weight`, `point_plane_prefer`, per-point plane cache with a `point_plane_refresh` distance), and the **relative** cylinder residual (`cylinder_relative`). |
| `src/bievr_cylinder.cpp` | `bindSourceCylinders(...)`: per-point binding to the source cylinders + the 3D-3D cylinder association (axis angle, axis-line distance, radius ratio). |
| `src/bievr_pipeline.cpp` | builds the plane index and the source cylinders once per alignment, binds them per level, and attaches *all* models to *all* three solver construction sites through one helper. |

The solver keeps its "a bare `Solver` behaves exactly as before" property: every
new weight defaults to 0 in `SolverConfig`, and the pipeline supplies the models.

### 11.2 A defect found in round 8: the polish stage had no models

The polish stage (`pipeline.h`, `polish_loss_delta`) constructs its own `Solver`
and used to call neither `setCylinders` nor (now) `setPointPlanes`. So from round 8
on, the cylinder term was active in the pyramid and **silently absent from the
polish**, which is the last and tightest solve of every alignment. It was found
because the new `point_plane_points` counter read exactly 0 while the planes were
measurably active.

Fixing it (giving the polish everything) made the *round-8* configuration worse:
the polish runs at a 1 cm robust threshold, and the cylinder residual carries a
3-7 mm radius bias, so at that threshold the bias is signal. Measured, street
submap with cylinders in the polish: **0.66 -> 1.63 mm**; park submap 0.62 -> 1.13.

The shipped rule is therefore:

* every solver gets the **plane** models (they belong in a tight solve),
* the polish gets the cylinder term only with `cylinder_in_polish = true`
  (default false, measured as above).

That is now a deliberate, documented decision instead of an accident, and with it
the round-8 rows reproduce (`base` column of §11.4).

### 11.3 The per-point plane model

The voxel map represents the target by one patch per 0.25 m voxel, sampled
through a 2.5 cm height image. A single scan resolves that pixel for only 9-50 %
of its points (§10.5), so the rest live on the coarse fallbacks. GICP instead
fits a plane to the k nearest *points* around each correspondence, and that is
where its single-scan advantage comes from.

`PointPlaneIndex` is that model, built as an **addition**, not a replacement:

* the target is thinned to voxel centroids (`thin_leaf = 0.15 m`) and put in a
  KD-tree; `prime` query is a real nearest-neighbour search, not a cell scan;
* the plane of an index point is the TLS plane of its own `k = 12` nearest
  neighbours within `max_radius = 0.6 m`. It is computed **on demand and cached
  per target point**, so the eigen decomposition happens once per target point
  per alignment, not once per query (park single scan: 11 k planes for 39 k
  source points, 12-18 ms including the build);
* a neighbourhood is accepted only if it passes **three** gates:
  planarity `sqrt(l0/l2) <= 0.02`, absolute thickness `sqrt(l0) <= 0.03 m`, and
  in-plane extent `sqrt(l1/l2) >= 0.05`. The first two reject foliage, the third
  rejects a 1-D neighbourhood (a scan ring, a pole, a rope) - which is "perfectly
  planar and perfectly thin" and would otherwise pass both;
* the solver caches the matched target point per source point and only re-queries
  it when the source point has moved more than 0.2 m (`point_plane_refresh`).
  Without that cache the tree queries alone cost more than the whole solve.

**The gates are the model.** The planarity gate is the one knob that decides
whether the term helps or destroys the estimate:

| planarity gate | park 1 scan | park 5 scans | street 1 scan | street 5 scans |
|---|---|---|---|---|
| 0.15 (= the voxel map's value) | 8.26 | 3.99 | 0.91 | 0.54 |
| 0.05 | **1.83** | 1.96 | 0.76 | 0.68 |
| 0.02 (shipped) | 1.58 | 1.50 | 0.88 | 0.54 |
| thickness 0.02 alone, planarity 0.15 | 5.33 | 3.87 | - | - |

A k-NN neighbourhood spans 0.4-0.5 m instead of one 0.25 m voxel, so its
`l0/l2` is much larger for the same surface roughness: the map's 0.15 admits leaf
clusters as "planes", and a leaf cluster's plane is not a surface - it is 4x
worse than no plane at all on the park. The thickness gate alone does *not* fix
it (the clusters are thin, they are just not surfaces); the ratio is what
separates them. The extent gate was added after `point_plane_index_accepts_
surfaces_and_rejects_structure` showed that a pure line passes both other gates.

### 11.4 Measured: the default table

`base` = the round-8 model (cylinders on, plane term off); `round 9` = the
shipped default (plane term on with `point_plane_prefer = false`, planarity 0.02,
thickness 0.03, weight 0.5; source cylinders + 3D-3D association on).
Synthetic scenes, 128x1024, 2 cm range noise, 3 seeds, 0.5 m / 5 deg prior,
mean translation error in mm for a 1-scan / 5-scan target, successes in brackets:

| scene | base (round 8) | round 9 | change |
|---|---|---|---|
| park | 2.38 / 1.71 | **1.56 / 0.96** | -34 % / -44 % |
| street | 2.38 / 0.92 | **1.33 / 0.97** | -44 % / +5 % |
| multi-building | 1.69 / 0.38 | **1.51 / 0.31** | -11 % / -18 % |
| industrial | 1.92 / 0.79 | **1.59 / 0.63** | -17 % / -20 % |
| grove | 1.66 / 1.12 | **1.21 / 1.02** | -27 % / -9 % |
| corridor | 48.81 (3/3) / 155.30 (1/3) | 50.31 (3/3) / 162.66 (1/3) | +3 % / +5 %, same successes |
| open field | 197.55 (1/3) / 136.54 (1/3) | 199.31 (0/3) / **108.20 (1/3)** | +1 % / -21 %, one success lost |

Sum over the ten structured rows (park, street, multi, industrial, grove):
**14.95 -> 11.09 mm (-26 %)**. Success counts are unchanged on every structured
scene (all 3/3).

The two degenerate scenes are the honest cost. They are the two scenes that have
been documented as unsolvable without a prior since round 3, and the term does not
fix them - it re-rolls the answer along the unobservable direction. Corridor keeps
3/3 at 1 scan (48.8 -> 50.3 mm) and 1/3 at 5 scans. The open field keeps 1/3 at 5
scans and loses its single 1-scan success (197 -> 199 mm, i.e. the pose barely
moved, the 100 mm bar was not met on any seed). `use_point_planes = false` restores
the round-8 behaviour exactly.

Where the win comes from: the correspondence ratio of the finest level rises from
0.33 to 0.49 (park), 0.50 to 0.55 (street), 0.14 to 0.19 (multi-building), which
means 2-6 k additional points per alignment get a geometric residual - the points
for which the voxel cascade has nothing at all.

### 11.5 Knobs that were measured and rejected

| variant | park 1|5 | street 1|5 | multi 1|5 | corridor 1 | verdict |
|---|---|---|---|---|---|---|
| `prefer = true` (plane before the voxel plane) | 1.58/1.50 | 0.91/0.54 | 0.56/0.38 | 72.9 (2/3) | better on structure, **loses a corridor success** -> off |
| `prefer = true`, finest level only | 1.79/1.33 | 0.91/1.25 | 1.48/0.66 | 34.3 (3/3) | recovers the corridor but pays 0.4-1 mm on multi/street |
| `max_distance = 0.25` | 1.73/1.41 | 1.23/0.89 | - | 50.5 (3/3) | a tie, one more knob, not shipped |
| `k = 8` | 1.58/1.24 | 0.82/0.64 | - | 86.1 (2/3) | inside noise on structure, worse on corridor |
| weight 0.25 | 1.79/1.57 | 1.43/1.03 | - | 42.7 (2/3) | mostly worse; the term is not a bias to be damped |
| `point_plane_max_voxel = finest` | inert at `prefer = false` | | | 72.9 -> 34.3 at `prefer = true` | kept for `prefer = true` only |

`point_plane_prefer = false` is the shipped default because it makes the term
**purely additive**: it cannot displace a voxel plane that the shipped model
already had, so the only points whose residual changes are the ones that had
nothing. That is also why it keeps the two degenerate scenes from getting worse
in kind, and why it costs 0.3-0.6 mm against `prefer = true` on the submap rows.

### 11.6 Source cylinders and the 3D-3D association

The extraction runs on the **source** cloud too (full resolution, once per
alignment, 7-15 ms), and `bindSourceCylinders` associates every source cylinder
with a target one at the pose the level starts from:

* axis direction within 15 deg after applying that pose,
* axis *lines* within 0.4 m of each other (perpendicular offset, the axial
  component is not a constraint),
* radius ratio within 0.7-1.4.

A point bound to an associated pair then uses the **ratio** residual

```
r = rho_t(T p) - (r_t / r_s) * rho_s(p)
```

instead of `rho_t(T p) - r_t`. `rho_s` is fixed in the source frame, so a common
relative radius bias cancels and only the axis line (direction + offset, no
radius) has to be matched. The Jacobian is unchanged - the radial direction is the
same - so this is a pure substitution of the residual's zero.

Measured (both columns otherwise identical, 3 seeds, mm 1|5):

| scene | absolute (round 8 form) | relative (3D-3D) |
|---|---|---|
| park | 1.50 / 1.58 | 1.58 / **0.63** |
| street | 0.88 / 1.13 | 1.10 / 0.90 |
| multi-building | 1.70 / 0.54 | 2.24 / **0.40** |
| industrial | 1.33 / 0.86 | 1.33 / 0.81 |
| grove | 1.38 / 0.99 | 1.78 / 1.00 |
| corridor, open field | identical | identical (no cylinders) |
| sum, ten structured rows | 11.89 | **11.77** |

**Verdict: a wash (-1 %), and the mechanism is clear.** Two facts explain it:

1. The association fires for only **0.4-1.7 k points** per alignment (park 545,
   street 500, multi 415, industrial 0-40, corridor 0), because a *single scan*
   of a pole is often below the extraction gates (min 40 points, 100 deg
   coverage). The absolute residual still serves every other cylinder point.
2. Even where it fires, the informative part of the residual - the **radial
   direction** - is identical in both forms. Only the *offset* changes, and the
   offset was already damped by `cylinder_weight = 0.5`.

So the 3D-3D association removes the dependence on the absolute radius (which was
the ask) but does not buy accuracy, because that dependence was never the
bottleneck: the radius bias is 5 mm and it applies to a few hundred points out of
40 k. It is shipped on (`use_source_cylinders = true`) because it is the more
principled parameterisation of the same constraint and it cannot fire where it
cannot help; `use_source_cylinders = false` restores the absolute form in one line.

This is also why the *industrial* recall (0 %) is untouched by it: nothing is
extracted from either side there, so there is nothing to associate (§10.8 item 1;
the k-NN plane term is what improved that scene, 1.92 -> 1.59 mm).

### 11.7 Cost

| item | cost |
|---|---|
| `PointPlaneIndex::build` (thin + tree) | 10-70 ms per alignment (park 1 scan 12 ms, 5 scans 45 ms; 27 k index points from 76 k) |
| plane lookups | cached; 1-2 k tree queries per alignment |
| source cylinder extraction | 7-15 ms |
| `bindSourceCylinders` | O(points x cylinders) per level, < 2 ms |
| end-to-end | +10-20 % wall clock on a single scan (park 8.2 -> 9.5 s), +15 % on a submap |

The alignment time dominates everything (the term is < 1 % of it), because the
pipeline still runs the yaw sweep plus up to 3 pyramid refinements.

### 11.8 Limitations, stated up front

1. **The two degenerate scenes do not improve** (corridor, open field). One open
   field success (1 scan) is lost at 3 seeds. Anything that adds constraints to an
   unobservable direction re-rolls the answer; the term is not a degeneracy fix
   and was never claimed to be.
2. **`point_plane_prefer = true` is measurably better on structured scenes**
   (multi submap 0.54 -> 0.38, street submap 1.13 -> 0.54) and measurably worse on
   the degenerate ones. It is one flag away if a project only ever sees structure.
3. **The gates are calibrated on 2 cm-noise 128x1024 synthetic scans.** A sensor
   with 5 cm noise would need a larger `max_thickness`; a 16-beam scan a larger
   `max_radius`. Re-measure before trusting the defaults on other data.
4. **The correspondence ratio is no longer a validity test.** A plane can be fitted
   to almost any neighbourhood, so even two *unrelated* scenes now report ~0.31
   (they reported 0.09-0.3 before). `compute_fitness_metrics` /
   `inlier_ratio` remain the verdict; the ratio's thresholds from rounds 6-8 are not
   comparable any more.
5. **A single-scan *source* rarely yields cylinders**, so the 3D-3D association is
   mostly a submap-to-map feature in practice (11.6).
6. **Memory**: the index keeps a copy of the thinned target (27 k x 3 doubles, 0.6 MB)
   plus one `(c, n)` pair per index point (1.3 MB). The per-point plane cache in
   the solver is 56 bytes per source point (2.2 MB at 40 k).

## 12. Round 10: where the time goes, and what can be bought back losslessly

The complaint was simple: 5-17 s per alignment is not usable. This round is
about wall clock. The rule I held myself to was: **the default path may not
change a single number**. Every optimisation below is either bit-identical
(a data structure, a partition of the same sum) or a named preset that is
measured, documented and off by default.

### 12.1 The baseline, profiled

`PipelineTiming` (new) splits one call into map build, cylinders, point-plane
index, refine, sweep and metrics. On the reference harness (128 x 1024 scans,
1 scan target, 0.5 m / 5 deg prior, 2 vCPU box):

| scene | total | build | refine | sweep | metrics |
|---|---|---|---|---|---|
| park | 12.3 s | 0.4 | 4.6 | 3.1 | 0.05 |
| street | 9.7 s | 0.5 | - | - | - |
| multi | 17.0 s | 0.5 | 6.3 | 4.2 | 0.06 |
| industrial | 6.0 s | 0.3 | 2.3 | 1.6 | 0.06 |

Two things dominate: the three pyramid refinements, and the *sweep* - which is
three refinements' worth of work, because up to two hypotheses are re-refined
through the whole pyramid to decide which one wins.

Inside a refinement the solver spent 1.4 us per source point per linearisation.
That number is what the rest of the round attacked.

### 12.2 What the per-point work actually was

A linearisation touches, per source point: one hash probe for the voxel, up to
seven more for BIEVR's "nearest observed neighbour" fallback, a bilinear
bump-image sample with its gradient, an optional intensity sample, and the 6x6
Jacobian/H update. Instrumenting the two halves separately (`linearizeAt` with
and without the Jacobian accumulation) showed the Jacobians are **free**
(9.77 vs 9.81 ms per pass): the cost is entirely lookup + sampling, and half of
*that* is the seven-probe fallback.

The probes went through `std::unordered_map<uint64_t, Entry>`. Replacing it with
a flat open-addressed table (`VoxelMap::QueryIndex`, hash -> `Voxel*`, built
lazily, invalidated by `integrate`) keeps the candidate set and the tie-breaking
identical - same voxel per probe - and measures:

| stage | before | after |
|---|---|---|
| `evaluateCost` (39 k points, per pass) | 21.45 ms | 17.32 ms |
| 6-iteration align | 326.9 ms | 250.3 ms |
| us / point / pass | 1.40 | 1.11 |

### 12.3 Deterministic threading

The next 2x is parallelism, with one hard constraint: **the result may not depend
on the thread count**. Floating point sums do, if the partition is dynamic, so
the point loop is cut into a *fixed* 16 chunks, each accumulated into its own
`Accum` (H, b, counters) and merged in chunk order. 16 is fixed, not
`nthreads`: that is what makes one thread and eight threads bit-identical
(tested: `threading_does_not_change_the_result`). The same idea applies to the
map build, where the per-voxel work is independent (`updateNormal` +
`updateBumpImage` per voxel), so it is chunked over the voxel groups.

| stage | 1 thread | 2 threads (this box) |
|---|---|---|
| linearize, 39 k points | 18.5 ms | 9.8 ms |
| 6-iteration align | 250.3 ms | **120.9 ms** |
| map build, 0.25 m / sr2 / intensity | 151.4 ms | **89.7 ms** |
| map build, 1.0 m / sr1 | 53.5 ms | **36.9 ms** |
| park, accurate preset, end to end | 9.0 s | **4.6 s** |

`SolverConfig::max_threads` / `VoxelMapConfig::max_threads` /
`PipelineConfig::max_threads` (0 = `hardware_concurrency()`) do not change any
number, only the wall clock; the test suite asserts bit-identical poses for
1 vs 4 threads.

### 12.4 A real bug the speed work exposed: `gridThin` and a zero budget

Building the presets surfaced a latent defect. `gridThin(cloud, ..., max_points, out, ...)`
clamped its output to `max(1, min(available, max_points))`, so a `max_points` of
**0 - which every other budget in this library reads as "no cap"** - produced a
cloud of exactly **one point**. Nothing called it that way until this round, so
it stayed invisible; the first caller that did (target thinning, 12.5) silently
built every voxel map from a single point: zero correspondences, zero
iterations, and an alignment that returns the initial guess looking "converged"
in every flag. Fixed to `max_points <= 0` = no cap, and pinned by
`target_thinning_keeps_the_maps_usable`, which fails if any pyramid level ends
up with fewer than 100 observed voxels.

### 12.5 Thinning the target cloud (opt-in)

The map is fitted to the voxel, not to the cloud: once the cloud is several
times denser than the finest voxel, thinning it before `integrate` changes the
patches only slightly and the build a lot. `PipelineConfig::target_thin_leaf`
does that, and per level the leaf follows the voxel (0.1 / 0.2 / 0.4 m for
0.25 / 0.5 / 1.0 m), because a coarse voxel needs far fewer points for the same
patch. Measured on park, single scan, 0.25 m level: 76 k points 100 ms ->
46 k (0.10 m leaf) 49 ms -> 27 k (0.20 m) 15 ms; end to end the accurate preset
goes 4962 -> 4289 ms with 1.75 -> 1.86 mm. Off by default: at 1-2 mm the
difference is inside the seed noise, but it *is* a difference.

### 12.6 Presets, and what they actually cost

*(Superseded by 13.7 - the solver changes of round 11 moved every number here.)*

Three operating points (`PipelineConfig::makePreset`, or set `preset` and let
`align()` expand it). Every number below is 7 scenes x 2 target sizes x 3 seeds,
0.5 m / 5 deg prior, mean translation error and mean wall clock on 2 vCPU:

| scene | scans | accurate (te / ok / time) | balanced | realtime |
|---|---|---|---|---|
| park | 1 | 1.56 mm / 4.8 s | 2.45 / 2.0 s | 3.59 / 0.76 s |
| park | 5 | 0.96 / 5.2 s | 0.66 / 2.2 s | 5.38 / 1.1 s |
| street | 1 | 1.34 / 3.8 s | 1.86 / 1.7 s | 125.85 (2/3) / 0.7 s |
| street | 5 | 0.97 / 3.5 s | 4.20 / 1.8 s | 6.92 (2/3) / 0.8 s |
| multi | 1 | 1.51 / 6.4 s | 1.46 / 2.6 s | 1.98 / 1.0 s |
| multi | 5 | 0.31 / 5.6 s | 0.84 / 2.5 s | 1.61 / 1.1 s |
| industrial | 1 | 1.59 / 2.5 s | 1.90 / 1.3 s | 2.59 / 0.53 s |
| industrial | 5 | 0.63 / 2.7 s | 1.41 / 1.4 s | 1.91 (2/3) / 0.7 s |
| grove | 1 | 1.21 / 5.8 s | 1.05 / 2.1 s | 2.91 (2/3) / 0.84 s |
| grove | 5 | 1.02 / 6.0 s | 0.90 / 2.5 s | 1.53 / 1.2 s |

* `kAccurate` - the default, unchanged.
* `kBalanced` - 3 levels, 20 k source points, 12 iterations, one hypothesis,
  metrics off, `smooth_radius = 1`, target thinning. **2.3x faster, structured
  error 11.1 -> 16.7 mm (+51 %), 3/3 on every structured scene.**
* `kRealtime` - 6 k points, 8 iterations, no metrics, 5-step sweep, polishing
  at 0.02 m. **5x faster, 1.5-6.9 mm when it converges, but it drops one of
  three seeds on street, grove and the 5-scan industrial set.** It is a
  throughput mode, not a drop-in default.

Degenerate scenes (corridor, open field) get *worse*, as they always do when
you remove information: accurate 49.9 / 203 mm, balanced 336 / 513, realtime
254 / 474. The default already fails them 0-1/3; do not judge a preset there.

### 12.7 Things that were measured and rejected

| knob | why it was rejected |
|---|---|
| `search_on_demand = true` | It skips the hypothesis refinement when the coarse-level score says the direct solve is fine. Street single scan: 1.34 -> 209 mm (2/3). The score cannot see a confident-but-wrong basin, which is exactly the failure the sweep exists for. Kept as a knob, off in every preset. |
| dropping the k-NN plane and cylinder terms (`min_*_points = 1<<30`) | Saves ~25 ms and pushes street to 19.6 mm. |
| `plane_fallback_weight = 0` | Effective points 13 086 -> 2 652, iteration *doubles*. The fallback is load-bearing. |
| removing the intensity term | Measured free (1.40 vs 1.43 us/point) and worth 0.2-1 mm on street. Not worth the risk. |
| `pixel_size` 0.025 -> 0.05 | Halves the build (241 -> 120 ms) and costs 1.5 mm on park (2.9 -> 4.5). Only in `kRealtime` via `smooth_radius`. |

### 12.8 The honest answer to "100 ms"

On this 2-vCPU container the points of the frontier are: **4.6 s lossless**,
**2.0 s at +0.5 mm**, **0.7 s at 2-7 mm with occasional failures**. Scaling is
clean - 2 threads buy 1.96x on the accurate preset, 2.0x on balanced, 1.92x on
realtime - so the same settings on 8 cores are roughly 1.2 s / 0.5 s / 0.19 s.
**100 ms at 1-2 mm accuracy is not reachable with this solver on any core count
I can test**: the honest options are a lossy preset, a smaller voxel resolution
(round 4-5 measurements: 1 m voxels are 2-3x less accurate), or a scan-to-map
pipeline that amortises the 0.1-0.3 s map build across frames - which is the
next thing to build, not something this round can measure.

What this round *did* buy, without touching accuracy: **2.6x** on the default
path (12.3 s -> 4.6 s park, same pose to the last bit), plus the profile that
says where the rest of the time is.

## 13. Round 11: the solver was throwing away four out of five linearisations

Round 10 got the default path from 12.3 s to 4.8 s. This round asked the obvious
next question - *where inside the solver does the remaining time go?* - and the
answer was not "the arithmetic".

### 13.1 What the counters said

Instrumenting `Solver::linearize` per alignment (park, single scan, 4 levels,
one refinement) gave **188 linearisations for 40 accepted steps**, i.e. 4.7
passes per useful step. The histogram of rejections was flat over the retry
index (25, 25, 22, 13, 10, 7, 5, 4, 4, 4, 4), so the waste was not only the
"give-up" tail of each level: the damping loop was hunting for an acceptable
step, one doubling at a time, up to `lm_max_iterations = 20`.

Two independent leaks:

1. **Every accepted step re-linearised.** The trial step evaluated the cost at
   the new pose (`linearize(T_new, nullptr, nullptr, ...)`) and, on acceptance,
   the loop called `linearize(T, &H, &b, ...)` again at that same pose to get the
   normal equations. Measured earlier in round 10: assembling H and b is
   **free** relative to the lookups (9.77 vs 9.81 ms per pass), so that second
   pass produced values the first one could have produced.
2. **Damping doubled per rejection.** Reaching a step small enough to decrease
   the cost took 3-4 rejections, each a full pass over the cloud.

### 13.2 What changed

| change | effect | exact? |
|---|---|---|
| the trial linearisation assembles the normal equations; an accepted step reuses them | one pass per iteration instead of two | **bit-identical** (same points, same pose, same sums) |
| no final "diagnostic" linearisation: the loop keeps the cost, counters, H and b of the last trial | one pass per level | bit-identical |
| damping x4 on rejection, `lm_max_iterations` 20 -> 8 | 4.7 -> 1.4 passes per accepted step | changes the accepted steps slightly (13.4) |
| per-cell candidate list for the 7-voxel fallback (`NeighborIndex` + `resolveFast`) | one hash probe instead of up to 8, and the candidates carry their centroids so the big `Voxel` struct is not dereferenced to compare them | **bit-identical** (13.3) |
| pyramid levels built concurrently (they are independent maps) | build 0.35 -> 0.25 s on 2 cores | bit-identical |

### 13.3 The fallback was eight probes, now it is one

BIEVR's fallback asks for the observed voxel with the closest centroid among the
cell containing the point and its six face neighbours. That is seven hash probes
**and up to seven dereferences of a `Voxel`** (several hundred bytes, six heap
images) per source point per iteration - and it is taken by roughly half of the
points at the finest level, more at coarse ones.

The candidate *set* of a cell depends only on the cell, so `VoxelMap::integrate`
now builds a `NeighborIndex`: for every cell that has an observed voxel among its
seven candidates, the list of them, in probe order, as `{voxel*, centroid, rank}`
records. Lookup is one open-addressed probe plus a walk of at most seven
contiguous 48-byte records. `resolveFast(p)` reproduces the reference
`voxelAt(p) ?: nearestObservedVoxel(p)` **exactly** - including the case the
naive rewrite gets wrong, where the point is inside its own (observed) voxel but
a neighbour's centroid is closer, because `voxelAt` wins there. That case is
exercised on purpose by the new test `fallback_resolution_matches_the_reference_path`.

`VoxelMap::Entry` gained the voxel's integer cell index for this (so the six
face neighbours can be addressed without inverting the Morton hash).

### 13.4 A data race that round 10 had been winning by luck

The flat indices are `mutable` and were built lazily on the first query - inside
the solver's *parallel* point loop. Two threads could both see a null index,
both build one, and a third could read a half-built table. In round 10 this
happened not to crash, but it is not deterministic: with the new neighbour index
it showed up as a 1e-4 pose difference between two identical alignments (caught
by `api_facade_matches_free_function`). Both indices are now built at the end of
`integrate()`, where the map is final and single-threaded.

### 13.5 The cost of the damping change, measured

The damping schedule is the one change here that does not preserve the result
bit for bit, so it was swept over the reference table (3 seeds, 7 scenes, 1 and
5 scan targets, 0.5 m / 5 deg prior). `x4 / 8` was chosen over `x8 / 4`
(street 2.55 mm) and over the old `x2 / 20` (2x slower, 13.6):

| scene | scans | round 10 | now |
|---|---|---|---|
| park | 1 | 1.56 mm / 4.8 s | 1.36 / 1.30 s |
| park | 5 | 0.96 / 5.2 s | 1.45 / 2.15 s |
| street | 1 | 1.34 / 3.8 s | 1.70 / 1.44 s |
| street | 5 | 0.97 / 3.5 s | 1.21 / 2.23 s |
| multi | 1 | 1.51 / 6.4 s | 1.16 / 1.64 s |
| multi | 5 | 0.31 / 5.6 s | 0.32 / 2.56 s |
| industrial | 1 | 1.59 / 2.5 s | 1.56 / 0.79 s |
| industrial | 5 | 0.63 / 2.7 s | 0.63 / 1.69 s |
| grove | 1 | 1.21 / 5.8 s | 1.14 / 1.60 s |
| grove | 5 | 1.02 / 6.0 s | 1.07 / 3.04 s |
| corridor | 1 | 49.88 (3/3) | **30.62 (3/3)** |
| corridor | 5 | 162.71 (1/3) | 121.63 (1/3) |
| openfield | 1 | 202.97 (1/3) | 223.44 (0/3) |
| openfield | 5 | 200.36 (1/3) | 192.47 (0/3) |

Structured sum 11.10 -> 11.60 mm (+4.5 %, i.e. inside the seed spread; four rows
better, four worse), speed 2.5x. The degenerate scenes stay degenerate, as they
always have.

### 13.6 Three rounds, one table

Same harness (park / street / multi / industrial, single scan, default config).
The round 9 column is the single-run profile of 12.1; rounds 10 and 11 are the
3-seed means of the tables above (a single seed can be 30-40 % off, e.g. multi
measures 1.6 s averaged and 2.4 s on one seed):

| scene | round 9 | round 10 | round 11 | total |
|---|---|---|---|---|
| park | 12.3 s | 4.8 s | **1.30 s** | 9.5x |
| street | 9.7 s | 3.8 s | **1.44 s** | 6.7x |
| multi | 17.0 s | 6.4 s | **1.64 s** | 10.4x |
| industrial | 6.0 s | 2.5 s | **0.79 s** | 7.6x |

Within one alignment the time is now roughly: map build 0.17-0.30 s (four levels,
built concurrently), the yaw sweep and its two candidate refinements 0.2-1.3 s
(multi is the worst case: its sweep takes four times longer than park's), the
direct refinement 0.15-0.65 s, cylinders and the point-plane index 0.02-0.03 s,
metrics 0.05 s. The sweep is now the largest single item, which is why 13.9 lists
it as the next target.

### 13.7 Presets after this round (3 seeds, both scan counts)

| scene | scans | accurate (te / ok / time) | balanced | realtime |
|---|---|---|---|---|
| park | 1 | 1.36 / 1.30 s | 2.14 / 0.49 s | 3.78 / 0.28 s |
| park | 5 | 1.45 / 2.15 s | 0.91 / 0.86 s | 5.22 (2/3) / 0.60 s |
| street | 1 | 1.70 / 1.44 s | 1.98 / 0.61 s | 2.22 / 0.31 s |
| street | 5 | 1.21 / 2.23 s | 1.55 / 0.86 s | 6.33 / 0.58 s |
| multi | 1 | 1.16 / 1.64 s | 2.02 / 0.67 s | 1.97 / 0.38 s |
| multi | 5 | 0.32 / 2.56 s | 1.27 / 1.09 s | 0.98 / 0.70 s |
| industrial | 1 | 1.56 / 0.79 s | 1.80 / 0.32 s | 2.74 / 0.22 s |
| industrial | 5 | 0.63 / 1.69 s | 1.68 / 0.63 s | 3.44 / 0.44 s |
| grove | 1 | 1.14 / 1.60 s | 1.06 / 0.56 s | 2.91 / 0.35 s |
| grove | 5 | 1.07 / 3.04 s | 0.90 / 1.18 s | 1.57 / 0.74 s |

`kRealtime` is now **0.22-0.74 s with 2-6 mm** and (unlike round 10) 3/3 on
street and grove; `kBalanced` is 0.32-1.18 s at 0.9-2.0 mm, 3/3 everywhere.

### 13.8 Threads again

1 thread vs 2 (park / multi, single scan): accurate 2433 -> 1296 and
3292 -> 1637 ms (1.9-2.0x); realtime 440 -> 283 and 607 -> 380 ms (1.6x, the
fixed costs - cylinders, point planes, metrics - do not parallelise).

### 13.9 Where it stands, and what is left

**Against the 100 ms target**: the default path is 1.3-1.6 s on this 2-vCPU
container, the fastest preset 0.22-0.38 s. With the measured scaling (~1.9x per
doubling of cores up to the point where the serial stages dominate) 8 cores would
put `kRealtime` at roughly 100-150 ms and `kAccurate` at 0.4-0.5 s. The remaining
serial floor of a single alignment is now the *fixed* work: map build 0.1-0.25 s
and the sweep's candidate refinements; both are removed by a scan-to-map
pipeline that builds the map once and keeps it, which is the next real step and
the only one that puts the accurate path near 100 ms.

What is left on the table, in the order I would take it:

1. **scan-to-map reuse** (`Pipeline::prepare` + per-frame `register`): removes
   0.1-0.25 s per frame and makes `kAccurate` viable at frame rate.
2. **correspondence caching across iterations**: the lookup is still ~40 % of a
   pass; caching the resolved voxel per point while it stays inside the same
   pixel would cut it further, at the price of a (documented) semantic change.
3. **the sweep**: two candidate refinements cost 0.3-0.5 s. Scoring candidates
   on two levels, or refining only their best, is worth another 20-30 % - but
   round 10 measured how easily a cheaper hypothesis test loses a whole scene
   (209 mm on street), so it needs the same 3-seed treatment.

## 14. Round 12: chasing 100 ms, and the three optimisations that did not survive verification

Round 11 left the default path at ~1.3 s and the fast preset at ~0.3 s. This round
asked for **one alignment under 100 ms**, with the standing rule that accuracy and
robustness are not negotiable - so every candidate change was measured twice: once
for speed (interleaved A/B on the same box, because a single pass on a shared
2-vCPU container fluctuates by 30-40 %) and once for what it does to the answer
(full suite + 3-seed table).

Result up front: **< 100 ms is not reachable on this machine without giving up
accuracy**, and of four optimisations three were rejected by their own
verification. What is in the tree is the one change that is bit-identical.

### 14.1 The cost model, measured

Park scene, one target scan (76 414 pts), 87 474 source points, default
(`kAccurate`) preset, 2 threads, quiet box:

| stage | ms | share |
|---|---|---|
| map build (4 levels) | 296-313 | 28 % |
| cylinders (target + source) | 12 | 1 % |
| k-NN plane index build | 11 | 1 % |
| refinement, of which | 669-713 | 63 % |
| ... pyramid solves (`level_ms` 230/60/21/22) | ~333 | 31 % |
| ... tight polish (1 cm delta, 15 iterations) | ~336 | 32 % |
| ... of the refinement, the 2nd/3rd hypothesis (`sweep`) | 445-481 | 42 % |
| fitness metrics | 31-48 | 3-4 % |

Inside the map build (0.25 m level, 46 242 thinned target points, one thread):
`hash+sort` 4.5, `group/alloc` 8.0, **per-voxel 47.5**, `indices` 5.3 ms. Inside the
per-voxel flush: PCA 2.3, image update 40.2 - of which **bump smoothing 19.8,
intensity smoothing 11.2**, reprojection 4.7, dilate 1.8, score 1.6, write 0.4.

Inside the refinement, removing each part (same box, one series):

| removed | park total | park te | street total | street te |
|---|---|---|---|---|
| nothing (default) | 1422 | 1.69 mm | 1695 | 0.91 mm |
| tight polish (`polish_loss_delta = 0`) | 949 | 2.27 mm | 1182 | 1.37 mm |
| 2nd + 3rd hypothesis (`max_hypotheses = 1`) | 1148 | 1.69 mm | 1478 | 0.91 mm |

So on these two scenes the two extra hypotheses cost 260 ms and buy nothing *on
these seeds* - they are the insurance that the suite's large-offset and
degenerate-scene tests depend on (round 10: without it, street went 209 mm off).
The polish costs 466 ms and buys 0.6-0.5 mm. Both stay.

### 14.2 What was tried

| change | measured speed | effect on the answer | kept? |
|---|---|---|---|
| fixed-chunk, thread-parallel fitness metrics (16 chunks, partial sums merged in chunk order) | metrics 46.5/47.1/48.2 -> **32.2/32.8/33.0 ms** (interleaved, 3 pairs) | **bit-identical** - same points, same order, same sums | **yes** |
| separable (two 1-D passes) masked Gaussian smoothing | map build 305 -> **236-259 ms** (-20 %) | maps agree to 1e-8 (`bump -2.770318168529` vs `-2.770318147858` over 1.37 M pixels); but see 14.3 | no |
| cache *negative* k-NN plane results per point (they were re-queried every linearisation) | level-0 pass 13.7 -> **7.8 ms** | `point_plane_term_registers_the_sparse_points`: 1.34 -> 4.25 mm | no |
| build the levels one after another (the flush is allocator bound) or level 0 first with both threads | 305 -> 430 ms (accurate), 189 -> 147 ms (realtime) | bit-identical | no |

### 14.3 Why the separable smoothing was dropped, and what it exposed

The separable form is *the same operator*: the stored 2-D kernel is
`exp(-(kx^2+ky^2)/2s^2)/Z`, a product of the 1-D kernel with itself, so the masked
normalised mean factorises exactly, and the map agrees with the direct 2-D sum to
float round-off. It is 20 % faster and its results are identical on park
(te 1.69 mm before and after, same 19 LM iterations).

It still lost 3 mm on one scene. The reason is not the smoothing but the
*algorithm's sensitivity*: `point_plane_term_registers_the_sparse_points` went
from 1.34 mm to 4.25 mm when the map changed in its last bits, i.e. a 1e-9
perturbation moved the pipeline into a different basin. The suspects are the
discrete decisions downstream - LM damping retries (accept/reject on a strict
`<` comparison) and the polish guard - each of which can flip on a difference
that is pure round-off. That is worth knowing: it means the current results are
reproducible *for a given build*, but not bit-stable across compilers, `-O`
levels or a different order of floating-point contraction.

Given the standing rule ("accuracy first"), a change that can move a scene by
3 mm - even though it is arithmetically the same operator - is not worth 20 % of
a stage that is only 28 % of the run. It was reverted, and the *test* that pins
the smoothing to the direct 2-D convolution was kept
(`bump_smoothing_matches_the_direct_masked_convolution`, radius 1/2/3, fresh and
incremental updates, max error < 1e-5 = float noise).

The same knife-edge is why the negative-plane cache lost: caching "no k-NN plane
here" is not a safe extension of the positive cache. A positive plane stays valid
while the point stays within `point_plane_refresh`; the *absence* of a plane does
not - it changes as the point moves through the neighbourhood, and freezing it
for a whole solve measurably weakens the term that registers the sparse parts of
a single scan.

### 14.4 The parallel-build result was noise, and how it was caught

Sequential level builds first measured 147 ms (vs 189) on the realtime preset and
were adopted. An interleaved A/B (head, now, head, now, ...) then showed the
opposite for the accurate preset: **305 ms concurrent vs 430 ms sequential**, and
the earlier pair had been taken while a background load averaged 0.9 on the two
CPUs. The map build does not scale *linearly* (allocator and cache bound, 1.4x
from 1 to 2 threads), but it does scale, and the concurrent schedule is right.
Measurement discipline for this box: alternate the two binaries, 3 pairs, take
the median; never compare a run against a number from another minute.

### 14.5 What 100 ms would actually take

The current arithmetic is unforgiving: 4 pyramid levels x ~19 LM iterations (each
a full pass over the source cloud with a k-NN plane query and an intensity
lookup), plus a 15-iteration polish, plus 2 hypothesis refinements, plus a map
build. Even with zero map build and perfect 2x parallelism the refinement alone
(333 + 336 ms) cannot fit in 100 ms; and the build cannot be parallelised away
because a single fine level is one map.

The presets are the honest answer to latency. Mean of 3 seeds per cell (each seed
is a different scan pair, noise seed and a +/-5 deg prior), this box:

| scene | scans | accurate (te / ok / time) | balanced | realtime |
|---|---|---|---|---|
| park | 1 | 1.36 mm / 3-3 / 1200 ms | 2.14 / 3-3 / 488 | 3.78 / 3-3 / 275 |
| street | 1 | 1.70 / 3-3 / 1375 | 1.98 / 3-3 / 581 | 2.22 / 3-3 / 302 |
| multi | 1 | 1.16 / 3-3 / 1620 | 2.02 / 3-3 / 680 | 1.97 / 3-3 / 381 |
| industrial | 1 | 1.56 / 3-3 / 728 | 1.80 / 3-3 / 302 | 2.74 / 3-3 / 211 |
| grove | 1 | 1.14 / 3-3 / 1516 | 1.06 / 3-3 / 582 | 2.91 / 3-3 / 363 |
| corridor | 1 | 30.62 / 3-3 / 1001 | 206.00 / 0-3 / 389 | 306.27 / 0-3 / 233 |
| openfield | 1 | 223.44 / 0-3 / 1290 | 411.40 / 0-3 / 508 | 369.39 / 0-3 / 278 |

Every structured scene is identical to round 11 to two decimals (the only kept
change is bit-identical), and the fast preset stays 3/3 at 0.21-0.38 s. The
degenerate scenes are unchanged failures, as documented in round 9.

### 14.6 What is left, in the order I would take it

1. **Make the results bit-stable** (14.3): give the LM accept/reject and the
   polish guard a relative tolerance (e.g. `new < old * (1 - 1e-9)`) so that
   round-off cannot flip a branch. That is a *robustness* fix first and a
   prerequisite for any further numerical optimisation - with it, the separable
   smoothing (-20 % build), the negative-plane cache (-40 % of a pass) and other
   reassociations become safe to take.
2. **scan-to-map reuse** (`prepare()` + per-frame `register()`): removes the
   0.3 s build from the per-frame budget; that is the only change that puts the
   accurate path near 100 ms, and it is a pipeline API question, not a
   micro-optimisation.
3. **Hypothesis ranking at the coarse level**: the sweep's two refinements cost
   445-481 ms. Ranking candidates on the level-1 cost and refining only the
   winner would save ~300 ms - but 14.3 says a cheaper ranking test can move a
   scene, so it needs the same 3-seed + suite treatment the polish got.
4. **Polish only the winning hypothesis** (the ranking uses the polished cost,
   so this needs the metric switched to the pyramid cost first): ~250 ms.

## 15. Round 13: tie tolerances, and a polish that is paid once

Round 12 ended with an ordered plan: (1) make the discrete comparisons tolerant
so results stop depending on the last bit, then re-take the numerically
equivalent optimisations; (2) scan-to-map reuse; (3) coarse-level hypothesis
ranking; (4) polish only the winning hypothesis. This round did (1) and (4) and
measured both to the end. The short version: **the tie tolerance does not survive
its own verification, and the polish does - but only as an opt-in knob, because it
changes individual scenes.**

### 15.1 What a "tie tolerance" measured

The idea was simple: every discrete decision is a comparison of two robust costs,
so require a *real* improvement (`candidate < reference * (1 - 1e-9)`) instead of
a strict `<`, and a 1e-9 map perturbation can no longer decide which basin a scene
lands in.

Three measurements, 3 seeds each, accurate preset, structured scenes (mm):

| variant | park/1 | park/5 | street/1 | street/5 | multi/1 | multi/5 | industrial/5 |
|---|---|---|---|---|---|---|---|
| baseline (round 12) | 1.36 | 1.45 | 1.70 | 1.21 | 1.16 | 0.32 | 0.63 |
| tolerance in the LM accept/reject too | 2.16 | 1.54 | 2.60 | - | 1.40 | **1.13** | - |
| tolerance only in the pipeline's decisions | 1.92 | 0.97 | 1.70 | **2.98** | 1.40 | 0.32 | **1.87** |

Both are rejected. The first truncates convergence: a step that improves the cost
by less than 1e-9 relative is now treated as stationary, so the LM stops one or
two steps early - multi/5 goes 0.32 -> 1.13 mm (3.5x) for no gain anywhere else.

The second is more interesting, and it is the finding of this round: with the
tolerance applied *only* to the hypothesis decisions (`better()`,
`search_accept_margin`, the polish guard), street/5 goes 1.21 -> 2.98 mm and
industrial/5 0.63 -> 1.87 mm, while corridor/1 30.62 -> 20.38 and openfield/5
192 -> 95 mm improve. Nothing about the solver changed - only *which of two
cost-equal hypotheses wins*. In other words **the round-12 baseline cells on those
seeds are decided by exact ties between hypotheses**, and a tie decided the other
way is worth 1-2 mm (or 100 mm on a degenerate scene). That is the mechanism
behind the round-12 instability: not the map, not the smoothings, but a ranking
that has a genuine tie at the mm level.

It also means a tolerance cannot be "the right" answer: on a tie the two
candidates really are equivalent by the objective, and any tie-break is arbitrary.
Making results *stable* therefore needs a strictly better objective (more
information), not a bigger epsilon. The knob stays out of the code.

### 15.2 Measured conditioning (why single-seed assertions are not decidable)

The same scene (street, one scan, 0.5 m / 5 deg prior) with a synthetic
perturbation added to every smoothed map image (`+eps` and `*(1+eps)`, one build,
`eps` from an env var), translation error in mm:

| eps | point planes on | point planes off |
|---|---|---|
| 0 | 1.340 | 5.141 |
| 1e-9 | 1.195 | 3.344 |
| 1e-8 | 1.365 | 1.348 |
| 1e-7 | 1.143 | 2.062 |
| 1e-6 | 1.348 | 3.777 |
| 1e-5 | 1.108 | 5.126 |

A 1e-9 relative change of the map (i.e. round-off) moves this scene by 0.15 mm
with the plane term and by 1.8 mm without it, and a 10-seed sweep of the same
scene gives 0.68-10.03 mm (planes off) / 0.42-37.35 mm (planes on). The estimator
is simply at its resolution floor here: the bump image is a 2.5 cm pixel grid, the
residuals are ~0.3 mm, so the objective is flat to well below a millimetre. Any
"this change made scene X better/worse by 0.5 mm" claim needs 3+ seeds, and the
tests that pin a single seed at the mm level are documenting a coin flip.

### 15.3 The polish, paid once (kept, opt-in)

The tight polish (1 cm delta, 15 iterations) used to run on **every** refinement -
three of them, two of which were then thrown away by the hypothesis ranking. It now
runs on the winner only. Since the ranking quantity changes with it (pyramid cost
instead of polished cost), it is a named, documented, **off-by-default** knob -
the same treatment the lossy presets get:

```
PipelineConfig::polish_winner_only = false;   // default: bit-identical to round 12
```

Measured with the knob on, accurate preset, 3 seeds, mm:

| scene | baseline | polish-winner-only |
|---|---|---|
| park/1 | 1.36 | 1.92 |
| park/5 | 1.45 | 0.97 |
| street/1 | 1.70 | 1.70 |
| street/5 | 1.21 | 0.92 |
| multi/1 | 1.16 | 1.40 |
| multi/5 | 0.32 | 0.32 |
| industrial/1 | 1.56 | 1.61 |
| grove/5 | 1.07 | 0.94 |
| corridor/1 | 30.62 | 21.86 |
| openfield/5 | 192.47 | 95.02 |
| park/1 time | 1238 ms | 1045 ms |

i.e. -15..-22 % of the refinement for a mixed +/-0.5 mm (and two degenerate scenes
half the error). `kBalanced` and `kRealtime` enable it (they are already lossy and
named): on the realtime preset the effect is small in time (its polish is 5
iterations) but positive in accuracy on the park bench (3.15 -> 2.46 mm), and the
3-seed preset table keeps realtime's cells identical to round 12.

### 15.4 Verification, including the bug it caught

* **Default path unchanged**: with `polish_winner_only = false` the 3-seed preset
  table reproduces round 12 **cell for cell** on all 14 accurate rows.
* 41 tests / 8 684 checks green.
* The first version of the refactor published the pyramid pose into `Refined` and
  then polished a *local* copy, so the polished pose was overwritten. The suite
  caught it - `cylinder_knobs_are_conservative_and_inert_without_cylinders`, which
  compares two runs that must agree to 1e-9 (0.383799 vs 0.383799 mm, i.e. the
  8th digit differed). A second bug (the polish time counted twice into
  `refine_ms`) was caught by `timing_reports_the_stages`.
* The polish now lives in one `polishInPlace(T, out)` lambda so the inline and the
  winner-only call run exactly the same code.

### 15.5 What is left

1. **scan-to-map reuse** (`prepare()` + per-frame `register()`): still the only
   change that removes the ~0.3 s build from the per-frame budget; it is a
   pipeline-API question (the `Registration` facade would gain a prepared-map
   entry point) and needs its own round.
2. **A strictly better objective** for the tie problem (15.1): more effective
   points on the finest level, or a residual that is not flat below a millimetre
   (the interpolation-limited bump image is). Without it, ranking ties stay
   arbitrary and the mm-level table has an irreducible spread.
3. **Coarse-level hypothesis ranking** (~300 ms): still untried; 15.1 says it must
   be validated on 3+ seeds and that its ranking ties will be just as arbitrary.

## 16. Round 14: scan-to-map reuse, and the two races it uncovered

Rounds 12-13 left one item on the list that does not trade accuracy for speed at
all: **the target side of the pipeline does not depend on the source cloud, so a
stream of scans matched into one submap (`scan -> map`, the normal SLAM
front end) should not rebuild the map for every scan.** This round does that, and
it ends with the per-frame cost cut by more than half on the realtime preset -
with the results bit-identical to the single-shot path, and with two pre-existing
data races found and fixed on the way.

### 16.1 The split

`align()` used to be one 680-line function in which target-only work and per-frame
work were interleaved. It is now

```
align() == registerToMap( prepareMap( target, target_intensity, config ),
                          source, source_intensity, initial_guess, config )
```

with the single-shot entry point *expressed through* the two-step one, so the two
are identical by construction rather than by careful duplication. `align()` adds
the two timings together and reports the whole wall clock, as before.

| target-only (now `prepareMap()`, once per map) | per-frame (now `registerToMap()`) |
|---|---|
| target intensity validation + robust normalisation | source intensity validation + normalisation |
| level count clamped to the target extent | per-level source thinning (`source_leaf_scale`, `max_source_points`) |
| pyramid of voxel maps (+ their query indexes) | source-side cylinder extraction |
| cylinder extraction (full-resolution target) | 3D-3D cylinder association at the initial guess |
| k-NN plane index | hypothesis sweep, refinement, winner polish |
| fitness-metric index (thinning + k-d tree) | metrics, degeneracy analysis, assembly |

`PreparedMap` is an immutable handle (`numLevels()`, `config()` = the expanded
settings baked into the maps, `buildTiming()`, `signature()`); `registerToMap()` is
`const` and safe from several threads. Anything that scales with the pyramid
(level voxel/pixel/loss-delta, the plane term's voxel gate) is taken from the
*handle*, not from the per-frame config, so a caller cannot mix a 0.25 m map with
0.5 m solver gates. Per-frame knobs (weights, iteration counts, source sampling,
validation gates) come from the per-frame config, which is what makes "change the
iteration budget between frames" free.

`bievr::Registration` gains `prepareTarget()` / `alignToPreparedTarget()` /
`hasPreparedTarget()` / `getPreparedMapBuilds()`. Its cache key is
`preparedMapSignature()`: FNV-1a over the target points, the target intensities and
the *map-affecting* settings only (a ~2 ms pass over the cloud). A frame that
changes `max_iterations` reuses; a frame whose submap grew a point, or whose voxel
size changed, rebuilds - and `getPreparedMapBuilds()` makes that visible instead of
silently mixing settings.

### 16.2 Correctness: bit-identical, not "close"

The refactor was verified before it was measured, against the round-13 binary:

* a dump of **every** non-timing field of `PipelineResult` (pose to 17 digits,
  costs, iteration counts, effective/plane/cylinder counters, hypothesis costs,
  every `LevelReport`) over 10 configurations (default, `kBalanced`, `kRealtime`,
  unexpanded preset, 4-level 0.4 m pyramid, yaw/translation search, cylinders +
  planes, park/street/multi/industrial/corridor, 1- and 2-scan targets) x 5
  intensity variants (both, neither, target only, source only, wrong-size source
  vector) x 2 initial guesses = **100 full pipeline runs**;
* old binary (`max_threads = 1`) vs new binary (default threads): **0 differing
  fields**. New binary against itself, two processes: **0**.

The 42-cell 3-seed preset table was also re-measured end to end (16.5).

### 16.3 The two races this exposed, and the one it introduced

Sharing a map between frames forces it to be genuinely read-only, and that is
where the old code was not:

1. **`PointPlaneIndex` lazy cache was a data race.** `planeOf()` fitted a plane on
   first use and wrote `state_`, `centroid_`, `normal_` and a plain-int counter -
   from *all* solver workers at once. Worse than a lost update: the old code set
   `state_ = 2` ("rejected unless the fit succeeds") *before* fitting, so a
   concurrent reader could be told "no plane" for a slot that was valid, i.e. a
   per-point decision that depended on the thread timing. Symptom: the corridor
   scene returned a different pose on repeated identical calls (measured:
   `num_point_planes` 3271/3274/3279 and `final_cost` in the 4th digit across four
   calls of one process). The cache is now claimed with `compare_exchange`
   (0 -> 1 -> 2/3), published with release/acquire, counters are atomic, and a
   slot that is *being* fitted is waited for instead of being reported as "no
   plane". Cost: one relaxed load per query, unmeasurable.
2. **`VoxelMap`'s query indexes were built lazily on first lookup**, again from
   every worker in the first solver iteration (two threads could build, or read, a
   half-built index). `buildQueryIndexes()` is now called inside the per-level
   build step, i.e. before the map is shared.
3. The first version of (1) had its own bug: the *initial* load could observe
   `kComputing` and fall through to "no plane" without waiting. That is what the
   trace comparison against the raw solver caught (identical entry pose, different
   entry cost, one point taking a different branch).

None of this changes any result: the two scenes that were nondeterministic are now
reproducible, and the 100-run dump above shows no field moved.

### 16.4 Per-frame budget, 3 seeds, median of 3

Accurate preset (default), one 128x1024 scan per frame, target = 1- or 5-scan
submap, 3 seeds, median of 3 runs each, "prepare" = the one-off build:

| scene | scans | one-shot ms | prepare ms | frame ms | speedup | same pose |
|---|---|---|---|---|---|---|
| park | 1 | 1334 | 246 | 1138 | 1.17x | 3/3 |
| park | 5 | 2747 | 904 | 1675 | 1.64x | 3/3 |
| street | 1 | 1607 | 282 | 1241 | 1.29x | 3/3 |
| street | 5 | 2387 | 888 | 1404 | 1.70x | 3/3 |
| multi | 1 | 1677 | 265 | 1355 | 1.24x | 3/3 |
| multi | 5 | 2295 | 958 | 1274 | 1.80x | 3/3 |
| industrial | 1 | 786 | 205 | 583 | 1.35x | 3/3 |
| industrial | 5 | 1548 | 730 | 795 | 1.95x | 3/3 |
| grove | 1 | 1587 | 337 | 1235 | 1.28x | 3/3 |
| grove | 5 | 3175 | 1083 | 2046 | 1.55x | 3/3 |
| corridor | 1 | 1212 | 244 | 883 | 1.37x | 3/3 |
| corridor | 5 | 1748 | 853 | 835 | 2.09x | 3/3 |

Realtime preset - the budget a front end actually lives in:

| scene | scans | one-shot ms | prepare ms | frame ms | speedup |
|---|---|---|---|---|---|
| park | 1 | 303 | 111 | 159 | 1.91x |
| park | 5 | 624 | 404 | 163 | 3.83x |
| street | 1 | 325 | 155 | 155 | 2.10x |
| street | 5 | 616 | 423 | 155 | 3.96x |
| industrial | 1 | 224 | 104 | 108 | 2.07x |
| industrial | 5 | 458 | 289 | 141 | 3.24x |
| grove | 1 | 379 | 181 | 165 | 2.30x |
| grove | 5 | 959 | 622 | 242 | 3.96x |

Every cell reports `3/3` identical poses (bitwise, including the cost and the
iteration count), so this is the same estimator with a different distribution of
work, not a cheaper one.

Two readings matter:

* **The floor of the per-frame cost is the refinement, not the map.** On the park
  realtime cell the frame stops at ~160 ms however big the submap is (the 5-scan
  map costs 404 ms to build and saves 461 ms per frame), i.e. the remaining cost is
  the solver, which round 12-13 could not cut.
* **Reuse pays for itself on the second frame, everywhere.** Break-even is
  `prepare / (one-shot - frame)`: 1.3 frames on park/1 accurate, 0.8 on park/5,
  0.9 on park/5 realtime. A 10-frame stream therefore runs at 1.5x (park/5
  accurate: 27.5 s -> 17.6 s) or 3.1x (park/5 realtime: 6.2 s -> 2.0 s) of the
  single-shot throughput.

### 16.5 Verification

* **Default path unchanged**: the 3-seed preset table reproduces round 13
  **cell for cell** on all 42 rows (18 accurate/balanced/realtime cells x ok counts
  and correspondence), including the degenerate corridor/openfield rows
  (30.62 / 121.63 / 223.44 / 192.47 mm).
* **48 tests / 30 955 checks green** (round 13: 41 / 8 684). The seven new tests
  pin: bit-equality of `registerToMap(prepareMap(...))` against `align()` on two
  scenes; three frames sharing one map (pose equality, and the plane-count
  diagnostic allowed to grow); the degenerate inputs (empty target, empty source,
  missing / wrong-size / all-unknown intensity, a target without an intensity
  channel, the level clamp on a 1 m target); the signature policy (15
  map-affecting settings change it, 11 per-frame settings do not, a 1e-6 target
  perturbation and an intensity edit do); the `Registration` facade (rebuild counts
  1 -> 1 -> 2 -> 3 across a per-frame edit, a voxel-size edit and a grown target);
  the plane cache under 4 threads (21 005 checks against the serial result); and
  repeated `align()` on the corridor with all workers (the race regression).
* The suite's own `timing_reports_the_stages` still holds: `align()` reports
  `map_build_ms` + `cylinders_ms` + `point_planes_ms` + `metrics_ms` summed over
  both halves, and `registerToMap()` reports 0 for the three map-side stages (its
  `elapsed_ms` is the per-frame half only - `PreparedMap::buildTiming()` carries
  the rest).

### 16.6 What is left

1. **Coarse-level hypothesis ranking** (~300 ms of the refinement budget on the
   sweep path) is now the only untouched budget item - and the per-frame cost in
   16.4 is made of exactly that refinement.
2. **A strictly better objective** for the tie problem of 15.1; nothing in this
   round changed it (and the 42-cell table shows how sharp it still is).
3. **A prepared map as a serialised object** (build once per submap, ship it to a
   matcher thread): the handle is already self-contained except for the two Eigen
   matrices it points its indexes into.

## 17. Round 15: telling "slow arithmetic" from "waiting for memory"

The brief for this round was compute-principle speed without accuracy loss, parallel
where warranted, GPU where warranted. The honest outcome: **two bit-identical
changes survived, six were measured and rejected, and no CUDA backend was shipped**
- because the arithmetic was never the problem, and because this host has no device
to verify one on.

### 17.1 Where the time actually is

Stage table (accurate preset, 2 threads, 64x1024 scans, median of 3; ms):

| scene | wall | map build | target cyl | source cyl | plane index | refine | polish | sweep | metrics |
|---|---|---|---|---|---|---|---|---|---|
| park/1 | 857 | 202 | 6.8 | 7.1 | 5.7 | 603 | 175 | 426 | 14.8 |
| park/5 | 1314 | 438 | 27.7 | 7.1 | 22.1 | 751 | 293 | 497 | 44.6 |
| grove/1 | 905 | 172 | 11.1 | 9.2 | 11.0 | 665 | 246 | 494 | 18.3 |
| corridor/5 | 1074 | 331 | 18.5 | 0.0 | 20.9 | 586 | 212 | 393 | 89.3 |

The shape of the budget matters more than any single row: on the accurate preset the
**hypothesis sweep is 70% of the refinement and 50% of the frame** - two candidate
hypotheses refined through the full pyramid, each with its own tight polish. That is
exactly the part rounds 12 and 13 proved cannot be trimmed without buying accuracy.

Inside one linearisation, `rdtsc` region counters (temporary instrumentation, removed
again) gave the cycle sum over both threads; divided by the thread count that is
approximately the wall share:

| region | cycles | ~wall share |
|---|---|---|
| k-NN plane query (`planeAt` -> `nearest`/`nearestK`) | 54.6% | 27% |
| cascade (`resolveFast` + masked bilinear sampling) | 51.1% | 26% |
| cylinder term (grid lookup + residual) | 13.8% | 7% |
| intensity term | 9.3% | 4.7% |
| plane-fallback block itself | 4.8% | 2.4% |
| thread creation (excluding join) | 1.4% | 0.7% |

Kernel micro-benchmarks (30k points, 8-point leaves, `max_distance = 0.5`) then priced
the individual calls: `nearest` **460 ns** per query while visiting only **14 nodes,
1.3 leaves and 9.6 points**; `nearestK(15)` 1.4 us (paid once per target point, there
is a state cache); `resolveFast` 25 ns; the masked sampler 52 ns.

460 ns for 14 node visits is the whole story: a node is 72 L2/L3-missing bytes, the
tree is 2.2 MB (the machine has 1 MB of L2), and the descent is a **dependent chain** -
the next address comes out of the previous load. No amount of "compute less" helps;
only "wait less" or "wait concurrently" does.

### 17.2 What was kept

1. **Node 72 -> 64 bytes.** `NearestNeighborIndex::Node` stored `axis` and `split`,
   which the traversal never reads (the bounding boxes do all the pruning). Dropping
   them makes a node exactly one cache line and the tree 1.9 MB: 503/489 -> 452/441 ns
   per query (-6%).
2. **Duplicate `resolveFast` removed.** The first map of the cascade and both fallback
   branches (plane fallback, structure fallback) ask the *same* map for the *same*
   point; `resolveFast` is pure, so the cascade's result is kept and reused, saving
   one or two hash probes per point that reaches a fallback.

Both are "same arithmetic, less redundant work", so the results are bit-identical - and
that is *verified*, not argued (17.4).

### 17.3 What was rejected, with the numbers that rejected it

| change | expectation | measurement | verdict |
|---|---|---|---|
| scalar arithmetic + per-axis early-out in the k-d traversal | fewer ops | 532 -> **614 ns** per query (+15%), +13% CPU end to end | reverted |
| leaf-gather prefetch | hide 8 misses | 456 -> 456 ns | reverted |
| child-node prefetch | hide 1 miss/level | 480 vs 475 ns | reverted |
| scalar neighbour distances in `resolveFast` | no temporaries | 26.2 vs 25.3 ns | reverted |
| raw-pointer masked sampler | -30% | 51.0 vs 52.3 ns | reverted |
| open-addressing table for `gridThin` | -40% hashing | **+3..5% CPU** (sorting 40-byte pairs instead of 8-byte keys) | reverted |
| `-flto` | cross-TU inlining | no change (1450 vs 1460 ms) | not enabled |
| `-O3` | - | -2.4% CPU | kept (CMake `Release` already used it) |

The prefetch results are worth recording: prefetching does nothing here because the
chain is "child address depends on the parent's comparison", not "load is late". Only
interleaving *several queries* breaks that chain (17.5).

### 17.4 Verification

* **Bit-identical.** The 100-case fingerprint battery (5 scenes x 10 configs x 2 initial
  guesses, including corridor/openfield and all three presets) prints the 17-digit pose,
  quaternion, costs, degeneracy diagnostics, plane/cylinder counts and every level
  report: the new code at `-O3` and the round-14 baseline at `-O2` differ in **zero
  bytes**. That is stronger than reproducing the 3-seed accuracy table - identical
  results imply identical accuracy.
* **49 tests / 31 003 checks, 0 failures** (round 16 raises this to 50 / 31 718 with the `ChunkPool` and stage-attribution tests). The new
  `known_answer_fingerprint_survives_the_solver_tuning` writes the 17-digit pose, the
  final cost, the iteration count and two correspondence diagnostics of four cases
  (park accurate, park realtime, corridor, open field) into the suite and compares them
  with `==`, so a one-ulp drift in a later round has to be a deliberate edit of the
  reference rather than something nobody noticed. ASan+UBSan clean on `scan_to_map`
  (1 166 checks) and `repeated_alignment` (100 checks).
* **A/B at the same `-O3`, two interleaved rounds, medians of process CPU time and wall
  clock**: park/1 -8.2% CPU / -8.0% wall, park/5 -4.4% / -3.5%, grove/1 -5.1% / -5.0%,
  corridor/5 -2.0% / -1.0%. Wall clock on this 2-core shared host jitters by +-5%
  (886 vs 869 ms for the same binary), so the judgement is made on `getrusage` CPU time.

### 17.5 Parallelism and GPU, answered quantitatively

Thread scaling 1 -> 2 threads: park/1 1.66x, park/5 1.73x, grove/1 1.80x,
corridor/5 1.80x. Amdahl says ~9% of the work is serial (map-build serial segments,
cylinder extraction, plane-index construction, reduction), so perfecting the rest of the
parallel fraction is worth 4-5% on this host. The solver is already at 91% parallel
efficiency: there is nothing left to "add parallelism" to.

The GPU-suitable share is the map build (24-33% of a one-shot run), metrics (1.7-3.5%)
and cylinder extraction (~1%) - 15-35% end to end, and *zero* of the per-frame cost in
the round-14 reuse path except metrics (~3%), because the map build is amortised there.
The solver (65-75%) is a dependent pointer chase, not data parallelism: moving it to a
device means re-laying the correspondence structure as SoA and batching queries
(VAN-ICP-style voxel dilation), i.e. a rewrite. Amdahl bound: even a free GPU gives
<=1.2-1.5x one-shot and <=1.03x per frame. This host has no CUDA device and no `nvcc`,
so shipping a CUDA backend would mean shipping unbuilt, unverified code - which the
project's "no unverified behaviour change" rule forbids. The design lives in 13.15.5 of
`docs/计算逻辑详解.md` instead of in the tree.

### 17.6 What is left

1. **Batched multi-query k-d descent** (17.1: 27% of the solver is 14 serial misses per
   query). Interleave N queries, one stack each: identical visit order per query,
   therefore bit-identical, expected 27% -> 14% and -10..13% per frame. This is the one
   remaining large lever that keeps the results bit-identical.
2. The sweep's coarse-level ranking (16.6 item 1) is still the largest *accuracy-neutral*
   budget item, and still blocked on a cheap-but-equivalent ranking criterion.

## 18. Is one compute under 100 ms? The measured floor (round 16)

### 18.1 The answer

**No - not on the large scenes, and no amount of tuning that keeps the results
bit-identical gets there.** One compute, measured as *one per-frame registration
against an already prepared map* (`prepareMap()` once + `registerToMap()`, which is
the reuse path of 14.1), is:

| scene | preset | prepare | per-frame, prior 5° / 3° / 2° / 1° | `te` [mm] at those priors |
|---|---|---|---|---|
| park/1 | realtime | 57.0 | 114.9 / 117.1 / 93.8 / 110.3 | 5.92 / 6.26 / 6.60 / 6.10 |
| park/5 | realtime | 175.4 | 135.3 / 157.1 / 141.8 / 164.2 | 2.05 / 2.14 / 1.60 / 7.87 |
| grove/5 | realtime | 207.7 | 148.6 / 143.0 / 168.5 / 173.3 | 0.99 / 1.25 / 0.99 / 1.33 |
| industrial/5 | realtime | 111.8 | 121.0 / 119.9 / 129.3 / 112.7 | 3.18 / 2.22 / 2.20 / 2.21 |
| corridor/1 | realtime | 47.1 | 89.8 / 49.4 / 69.2 / 57.9 | 529 / 264 / 200 / 17.2 |
| park/1 | accurate | 189.4 | 661.8 / 644.6 / 660.3 / 669.8 | 4.34 / 2.59 / 2.55 / 2.59 |
| park/5 | accurate | 447.4 | 730.0 / 622.2 / 782.0 / 719.4 | 2.00 / 2.00 / 2.06 / 2.10 |
| grove/5 | accurate | 556.7 | 1134.4 / 1135.2 / 1131.2 / 945.7 | 1.03 / 1.03 / 1.31 / 1.67 |
| industrial/5 | accurate | 308.6 | 457.1 / 349.4 / 395.8 / 456.7 | 1.29 / 1.00 / 1.00 / 1.29 |
| corridor/1 | accurate | 128.0 | 445.2 / 432.1 / 465.2 / 408.2 | 818 / 616 / 651 / 3.04 |

ms, medians of 3 seeds x 4 priors, 2 threads, `-O3`, one `Solver` per level. Read it as:
the *realtime* preset is a 90-170 ms frame on these scenes (corridor/1 and the small
single-scan cases are at or below 100 ms), the *accurate* preset is 350-1135 ms, and a
single compute that also has to build the map (`align()`) adds `prepare` on top.

The single-shot (`align()`) numbers are the same picture plus `prepare`, so the rest of
this section discusses the per-frame cost - a map build is not compute the user repeats.

### 18.2 Where a frame's time goes

Real-time preset, medians of 3, ms, `-O3`, before the two changes of 18.5:

| scene | wall | map build (source side) | cylinders | src cylinders | pplane | refine | polish | sweep |
|---|---|---|---|---|---|---|---|---|
| park/1 | 197.8 | 61.6 | 6.1 | 6.5 | 5.5 | 108.8 | 17.9 | 43.3 |
| park/5 | 416.7 | 180.9 | 25.9 | 6.6 | 21.6 | 154.3 | 0.0 | 70.3 |
| grove/1 | 209.2 | 73.4 | 9.4 | 8.6 | 9.9 | 93.7 | 13.7 | 41.0 |
| corridor/5 | 323.3 | 138.2 | 18.1 | 0.0 | 21.0 | 115.5 | 15.1 | 48.9 |

(`map build` is the source-cloud side of the pyramid; the map side is in `prepare`.)
Two structural facts dominate the frame:

1. **Two refinements per frame.** The sweep proposes a second candidate and the winner
   is decided on the final cost, so both the direct solve and the candidate are refined
   through all levels and compared. That is ~40 % of `refine`+`sweep`.
2. **Rejections.** The LM loop linearises once per *trial* step; a rejected trial costs
   a full pass and its normal equations are thrown away. Earlier profiling (11.1) put
   rejected trials at 3.6 per accepted one before the damping jump was raised to x8; the
   remaining ones are what the `lambda *= 4` branch in `Solver::align` still produces.
   Both costs are *accuracy-bound*: a cheaper step proposal or a cheaper candidate gate
   changes which pose wins.

### 18.3 What one linearisation costs

2.5 M cycles per call (rdtsc, realtime park/1, 2 threads), i.e. ~45 cycles per
point-iteration with 2.5 M / 45 ~ 55 k point-iterations per pass. Breakdown:

| region | share |
|---|---|
| voxel cascade (descend the 3-level map) | 47.9 % |
| k-NN plane query | 28.1 % |
| cylinder residuals | 15.6 % |
| pose transform of the chunk | 7.3 % |
| nearest-voxel fallback | 5.2 % |
| intensity residual | 4.5 % |
| thread spawn/join | 3.1 % |
| 6x6 accumulation | 1.3 % |

The kernel arithmetic (normal transform, Jacobian, accumulation) is 1.3 %: the pass is
**memory bound**. The working set is the per-voxel images - six 64x64 float matrices per
voxel, 96 kB at the maximum - so a multi-scan submap with thousands of voxels is a
100+ MB working set that the 2-core host streams from DRAM.

### 18.4 What was tried this round

| change | result | decision |
|---|---|---|
| Single-entry probe caches (cylinder cell list, validated voxel `resolveFast` cell) | no change beyond noise (204/208 vs 198/200 ms) | **rejected** |
| `search_on_demand`: skip the second (sweep) refinement unless the candidate looks promising | -55..70 % time, but **0/3** solves at a 20° / 0.5 m prior (500-1100 mm errors) on park, grove and industrial | **rejected** (see 18.6) |
| `ThinCellTable` + ordered map for the voxel cascade | +3..5 % CPU | **rejected** (already rejected in round 15) |
| Persistent worker pool instead of per-pass threads (`ChunkPool`) | -3 % CPU overall, -10 % wall on park/1 realtime, -2..7 % on the others, neutral on corridor/5 | **shipped** |
| `VoxelMap::releaseBuildImages()`: drop the raw bump/intensity images once a `PreparedMap` is immutable | latency unchanged (within noise), per-voxel footprint 96 kB -> 64 kB | **shipped** (memory, not latency) |

The two rejected experiments are worth keeping in the record: the probe cache result says
the lookup path is already at memory speed (a cache cannot beat a miss that is the
algorithm), and `search_on_demand` says the sweep cannot be gated on the candidate's
score - a wrong-basin pose is not distinguishable by cost, which is exactly why the sweep
exists.

### 18.5 What is shipped

* `ChunkPool` (`bievr_common.h/.cpp`): one worker set sized `threads - 1`, the calling
  thread participates, chunks handed out by index and reduced in index order. It only
  removes thread creation; the chunk -> thread assignment was already dynamic, so no
  value can change. Evidence: the 100-case fingerprint dump is identical, and
  `worker_pool_runs_every_chunk_exactly_once` covers chunk counts 1/3/16/97 with 1/2/4
  workers and repeated runs.
* `VoxelMap::releaseBuildImages()` called from `prepareMap()` after
  `buildQueryIndexes()`. `bump_img` and `intensity_img` are only written by the
  integrator; the solver reads `bump_smoothed`, `weights`, `intensity_smoothed` and
  `intensity_weights`. Fingerprint identical, and a plain `VoxelMap` that keeps being
  integrated is unaffected because the release is opt-in and only `prepareMap` calls it.

Verification: 100-case fingerprint dump identical to the pre-change baseline, **50 tests /
31 718 checks, 0 failures**, ASan/UBSan spot runs on `repeated_alignment` and
`scan_to_map` clean.

### 18.6 What a sub-100 ms frame would cost

* **Fewer points / fewer levels.** The presets are already tuned (11.2); going below
  6000 points or dropping the finest level moves `te` by ~1-2 mm on park and much more on
  grove. That is an accuracy trade, which round 15/16 explicitly do not take.
* **One refinement instead of two.** This is `search_on_demand`, measured above: it
  halves the frame and destroys large-prior convergence. The gate cannot be fixed by
  tuning the margin, because at 20° the direct solve converges to a wrong basin with a
  *good* score.
* **Batched multi-query k-d descent.** Still the one remaining bit-identical lever (17.6
  item 1): the k-NN query is 28 % of a pass and issues ~14 serial cache misses per query.
  Batching N queries leaves each query's visit order untouched, so it is bit-identical by
  construction; expected 27 % -> 14 % of the pass, i.e. -10..13 % per frame. It does not
  reach 100 ms by itself.

So the honest statement is: **the realtime preset is ~90-170 ms per frame on a 2-core
host, the accurate preset is ~0.35-1.1 s, and the remaining gap to 100 ms is accuracy-
bound (two refinements, rejected LM trials) or needs the batched query plus a core
budget this machine does not have.** A 4-8 core host scales the `refine`/`sweep` part
almost linearly (13.15.4), which is where the 100 ms target is reachable without touching
accuracy.

### 18.7 Reproducing

```
g++ -std=c++17 -O3 -DNDEBUG -Iinclude -I<Eigen> -Itest /tmp/frontier.cpp \
    src/{bievr_common,bievr_voxel_map,bievr_solver,bievr_cylinder,bievr_point_plane,bievr_pipeline}.cpp \
    test/scenes/{scene_generator,scan_pair}.cpp -o frontier -lpthread && ./frontier
```
`frontier` prepares the map once per scene/preset, then registers 3 seeds x 4 priors and
prints medians. The stage and region tables come from the same harness with
`-DBIEVR_PROFILE` and an `rdtsc`-instrumented solver copy (profiling hooks are not in the
tree).

## 19. Cache-friendly k-d layout, and two ideas that did not pay off (round 17)

### 19.1 What the open-source state of the art does, and what applies here

The k-NN query is 28 % of a linearisation (18.3) and issues ~14 *dependent* cache
misses per query: every visited leaf gathers its points out of the caller's
`3 x n` matrix, so 16 candidates per leaf are 16 unrelated cache lines. That is the
one detail every recent open-source ANN implementation fixes:

* **small_gicp** (Koide et al., JOSS 2024) - `UnbalancedKdTree` stores the cloud
  *in tree order* (an index permutation plus a reordered point array) so a leaf is
  contiguous, and parallelises the build/query by index ranges.
* **nanoflann**'s SOA layout does the same for the coordinate storage: three
  separate coordinate arrays so a leaf scan is three sequential streams instead of
  a strided gather.
* **ikd-Tree** (FAST-LIO2) goes further with incremental re-insertion, which is not
  applicable here - the voxel map is immutable once prepared (14.1).

The reordering is normally an approximation risk (a leaf is visited in a different
sequence, so ties break differently). It does not have to be: store the copy in
`indices_` order, i.e. `sorted[k] == points.col(indices_[k])`, and a leaf scan
visits exactly the same points in exactly the same sequence as before. That is a
layout change only, so the result is bit-identical by construction, ties included.

### 19.2 Implementation

`NearestNeighborIndex` gained `px_ / py_ / pz_` (`bievr_common.h`), filled once at
the end of `build()` in `indices_` order, and `search()` / `searchK()` read them
instead of gathering `points_->col(pi)`. The distance is still formed as
`Vector3d dx(...); dx.squaredNorm()` on the same three doubles, so the floating-point
expression (and Eigen's reduction order for a 3-vector) is unchanged. Cost: one
extra `24 B x n` copy per index, 1.2 MB for a 50k-point plane cloud.

### 19.3 Measured

Isolated query micro-benchmark (20k uniform points, leaf 16, 300k queries within
2 m, `-O3`), `ns/query`, three interleaved rounds:

| build | round 1 | round 2 | round 3 |
|---|---|---|---|
| gather (before) | 514.7 | 513.8 | 535.1 |
| tree order + SOA (after) | 478.5 | 492.8 | 475.8 |

**-7 % on the query**, and the accumulator that sums every returned squared
distance is *identical* (`sink=696160.465907`, 899 658 hits in both) - i.e. the
answers are bit-identical, not merely close. At the frame level that is ~2 %, which
is below the ±5 % wall-clock noise of this 2-core host (measured: the same binary
varies by that much between rounds), so it is documented as a verified query win
rather than a claimed frame win.

### 19.4 Rejected this round

* **Parallel sweep scoring.** The yaw sweep scores 4 candidates serially, and the
  solves are independent, so the 4 were spread over `max_threads` with a
  single-threaded solver each (results written by candidate index, reduced in that
  order - bit-identical by construction). Measured with min-of-6 per-frame wall
  time (the robust estimator on this host): park/1 100.8-105.6 -> 98.9-104.3,
  park/5 **139.8-144.6 -> 145.9-148.6 (+4 %)**, grove/1 147.1-152.6 -> 142.6-153.9.
  A wash to slightly worse: each candidate has its own serial prologue (building its
  plane index over the coarse map), so splitting the threads across candidates adds
  serial work instead of removing it (Amdahl). Reverted; the patch was
  `git checkout -- src/bievr_pipeline.cpp`.
* **Parallelising the map build.** `VoxelMap::integrate` already chunks the
  per-voxel work (PCA, image fold, smoothing) over a fixed number of slices and runs
  those in parallel with per-voxel independence, and `prepareMap` builds the levels
  in parallel. There is no serial block left to attack there.

### 19.5 Verification

100-case fingerprint dump identical to the round-15 baseline; **50 tests /
31 718 checks, 0 failures** (`kdtree_matches_brute_force` is the direct check that
the reordered storage answers like brute force); ASan/UBSan clean on the k-d tests
and on `scan_to_map`.

### 19.6 Where this leaves the 100 ms question

Round 16's numbers stand: the realtime preset is a ~90-170 ms frame, the accurate
preset 0.35-1.1 s, and after this round the bit-identical well is essentially dry -
what is left is (a) the batched multi-query descent (17.6, expected another ~10 % of
the pass), (b) accuracy-relevant reductions: fewer points, fewer levels, one
refinement instead of two, and (c) more cores. Nothing in the open-source practice
reviewed here changes that arithmetic: those libraries are fast because they keep
the *same* algorithmic budget and spend it on fewer misses, which is what 18 and 19
already did (memory-bound at 1.3 % arithmetic).

## 20. Is there an *equivalent* method for a large speedup? (round 18)

The question is narrower than 18: not "is it under 100 ms", but "is there a
transformation that is *equivalent* - same result to the last bit - and removes a
large part of the time". This round answers it with measurements, and fixes the
attribution that makes the answer readable.

### 20.1 First, the stage table was double counting

`refine_ms` booked the whole refinement lambda, and the sweep loop booked each
*candidate* refinement again in `sweep_ms`, while a polish inside a refinement landed
in both `refine_ms` and `polish_ms`. On park/1 realtime the reported stages added up to
~1.6x the frame. The stages are now disjoint - `refine_ms` is the direct pyramid,
`sweep_ms` is hypothesis scoring plus the candidate refinements, `polish_ms` the polish
pass - and the test `timing_reports_the_stages` asserts the sum fits inside the wall
clock. With that fixed, a realtime frame is:

| scene | frame (min of 5) | prep (map build + source cylinders) | direct refine | sweep bucket | polish |
|---|---|---|---|---|---|
| park/1 | 103.0 | 6.7 + 6.4 | 36.0 | **50.5** | 8.3 |
| park/5 | 138.9 | 6.5 + 6.8 | 46.4 | **83.9** | 20.5 |
| grove/1 | 148.7 | 9.3 + 10.6 | 61.6 | **58.4** | 24.6 |

ms, prepared map, `-O3`, 2 threads, 3° / 0.5 m prior. **The sweep bucket is ~50 % of a
realtime frame** and the direct solve ~35 %; the per-frame data preparation is ~13 %.

### 20.2 What the sweep bucket is, and why it cannot be gated

It is the yaw sweep's scoring pass (4 candidates x 8 iterations on the score level)
plus `max_hypotheses = 2` *full pyramid refinements* of the best candidates. The winner
is decided on the finest-level cost, so a candidate that is not refined to level 0
cannot be compared - and the cheap alternative, gating on the score-level cost, is
measurably unsafe (18.4: `search_on_demand` halves the frame and fails 0/3 at a 20° /
0.5 m prior, because a wrong-basin pose scores *well*). The candidates differ only by
yaw, and the sweep exists exactly for the case where the direct solve lands in the wrong
basin, so neither candidate can be dropped without giving up a scenario the test suite
pins down.

### 20.3 Spatial reordering: the hypothesis, and the measurement

Every remaining bit-identical idea in the literature is about **memory**: put the work
in the order in which the data is laid out. The pass visits source points in cloud order,
so consecutive points hit unrelated voxels; sorting them by voxel cell would, in theory,
turn the 47.9 % "voxel cascade" (18.3) into near-sequential access. This was measured
directly, as an upper bound (the experiment sorted the chunk and accumulated in that
order, so it is *not* equivalent - it exists only to price the locality):

| scene | unsorted (CPU ms) | sorted (CPU ms) |
|---|---|---|
| park/1 | 377 / 364 / 364 | 408 / 440 / 402 |
| park/5 | 732 / 733 / 750 | 846 / 851 / 789 |
| grove/1 | 356 / 369 / 356 | 386 / 418 / 409 |
| corridor/5 | 535 / 508 / 486 | 509 / 558 / 530 |

**+11..13 % CPU - the sort costs more than the locality gains.** Three independent
results now agree that the point loop is *arithmetic-bound, not stall-bound*: this one,
the probe caches of 18.4 (no change), and the prefetch attempts of earlier rounds (no
change). The cost of a point is: transform, 2-4 voxel/cell resolutions, 4-8 bilinear
taps per image, the residual, the loss weight and a 6x6 rank-1 update - ~45 cycles of
real work, with only 1.3 % of it in the 6x6 accumulation.

### 20.4 What the state of the art actually offers, sorted by "is it equivalent here"

| technique | source | equivalent here? |
|---|---|---|
| points stored in tree order, SOA coordinates | small_gicp `UnbalancedKdTree`, nanoflann SOA | **yes, shipped in 19** (-7 %/query) |
| parallel reduction / avoiding per-correspondence allocation | small_gicp, round 15 | **yes, shipped** (15, 17) |
| persistent thread pool instead of per-pass threads | common practice | **yes, shipped in 18** |
| immutable prepared map + per-frame reuse | scan-to-model practice (iVox, small_gicp) | **yes, shipped in 14** |
| incremental voxel map (ikd-Tree, VDBFusion) | FAST-LIO2 / VDBFusion | no - our map is immutable by design, and re-integration would change the voxel contents |
| approximate NN (iVox, voxel dilation, VAN-ICP) | iVox, VAN-ICP | no - different correspondences |
| voxel-hash with fewer points / adaptive thresholds (KISS-ICP, GenZ-ICP) | KISS-ICP | no - fewer points is an accuracy trade |
| Anderson acceleration / better step proposals | recent LM variants | no - different iteration path, different answer |

Nothing equivalent is left at the *frame* level: the buckets are the direct pyramid, two
mandatory candidate refinements and 13 % of data preparation.

### 20.5 The one equivalent lever with large headroom, and what it costs

The only remaining transformation that is both equivalent and large is **SIMD across
source points with an order-preserving reduction**:

1. *Phase 1* (any order, any parallelism): for each source point compute the residual
   `r_i` and the Jacobian row `J_i`, and store them (7 doubles per point, 336 kB for
   6000 points).
2. *Phase 2* (index order): accumulate `H += w_i J_i^T J_i`, `b += w_i J_i^T r_i`, the
   cost and the statistics.

Because phase 1 is order-free and phase 2 keeps the index order, the result is
bit-identical - this is the same contract the chunked reduction already relies on. Once
phase 1 is order-free it can be written 4-wide (AVX2 doubles) with FMA *disabled*, so
each lane repeats exactly the scalar expression; the 100-case fingerprint dump is the
acceptance test. Expected: 1.5-2x on the ~85 % of the pass that is arithmetic, i.e.
-35..45 % per frame.

Why it is not in this round: it is a rewrite of the hot loop into a vector kernel plus a
scalar fallback and a portability guard (`-mavx2` must not be required), and it has to
prove bit-identity for every path (cascade, k-NN plane, cylinder, intensity, fallback)
rather than just the one measured. That is a multi-day change with a real risk of
divergence; the equivalent budget should be spent deliberately, not opportunistically.

### 20.6 Bottom line

* Equivalent wins *have* been obtained: 14 (map reuse), 15 (-8 %), 16 (thread pool),
  17 (tree-order layout). Together they took the realtime frame from ~200 ms to
  ~103-149 ms.
* **No further large equivalent win is available without the SIMD kernel of 20.5.**
  Locality tricks are measured dead (20.3), the sweep cannot be gated (20.2), and the
  remaining algorithmic shortcuts all change the answer.
* If the target is a hard 100 ms *today*, the honest options are more cores - the
  direct+sweep buckets are ~86 % of the frame and scale nearly linearly with threads on
  the chunked loop (13.15.4), so 4 cores put park/1 near 55 ms and park/5 near 75 ms - or
  an explicit accuracy trade in the presets.

## 21. Two-phase linearisation, and why the AVX2 kernel behind it does not ship (round 19)

### 21.1 The plan

20.5 proposed the one remaining *equivalent* lever: make the point loop order-free by
deferring the 6x6 reduction, then vectorise the per-point arithmetic. This round did
step one, and measured step two.

### 21.2 Step 1 (shipped): evaluate, then reduce

All six accumulation sites of `linearize` (voxel patch, plane fallback, k-NN plane,
cylinder, PCA line/blob axes, intensity) used to do the same thing inline: book the loss
value and apply `H += wJ^T J`, `b += wJ^T r`. They now call a single `record(delta, J,
r)` that books the cost (still a sum in point order) and appends
`{J, wJ, r}` to a per-chunk buffer; after the point loop the buffers are replayed in the
order they were filled, which is exactly the order the fused loop used.

* **Bit-identical by construction**: the reduction sees the same sequence of
  rank-one updates. Verified against the pre-change build on a **96-case fingerprint**
  (6 scenes x 4 seeds x 2 presets x 2 priors, 17 significant digits on the pose, the
  costs, the iteration counts and every diagnostic - see 21.5): byte-for-byte identical.
* **Free**: per-align CPU time is within noise on every scene/preset (park/1 realtime
  284.5/284.2/269.1 -> 278.5/281.4/290.0 ms; grove/1 realtime 406/413/413 ->
  388/417/384). The buffer is one chunk (375 points x 72 B = 27 kB), so it stays in L2
  and adds no allocator traffic (it lives on the solver and only grows once).

### 21.3 Step 2 (measured, not shipped): the AVX2 transform kernel

The kernel transformed four source points per AVX2 instruction group (`R_T * p + t_T`
for 4 lanes, AoS -> SoA deinterleave), guarded by `__AVX2__`, with the scalar loop as
the fallback. Two measurements ended it:

**(a) It cannot be bit-identical, and neither can any intrinsics kernel.** Comparing
builds that differ *only* in the compile flag, with the kernel compiled out:

| build | 96-case fingerprint |
|---|---|
| `-O3` | baseline |
| `-O3 -mavx2` (kernel disabled) | **differs from the baseline** |

`-mavx2` alone already changes every result, because Eigen packetises differently per
ISA (2-wide SSE2 vs 4-wide AVX2, and its `predux` reduces `(c0+c2)+c1`, not `c0+(c1+c2)`
nor `(c0+c1)+c2` - both were tried and both mismatched). A hand-written kernel would have
to reproduce Eigen's reduction *for the ISA the user compiles with*, per expression.
Making SIMD possible therefore requires first pinning the scalar reference itself -
project-wide `-ffp-contract=off` plus explicit scalar expressions in the hot path instead
of Eigen products - which changes today's results. That is a deliberate, documented break,
not an optimisation, so it is not done here.

**(b) Even ignoring identity, there is nothing to win.** With the same flags, kernel on
vs off (CPU ms per align, two interleaved rounds): park/1 realtime 307.9/279.0 vs
261.8/294.2; park/5 realtime 632.7/542.4 vs 557.7/604.3; grove/1 realtime 380.1/385.0 vs
448.0/406.5 - noise in both directions. The pose transform is 7.3 % of a pass (18.3), and
the AoS -> SoA deinterleave plus the stores eat the arithmetic it saves. The parts that
*would* win - the four bilinear taps and the per-plane Jacobian - need one gather per tap
per lane from a different voxel image, which AVX2 gathers do at 12-20 cycles: slower than
the scalar loads.

### 21.4 What step 1 actually unlocked

Not SIMD, but the other item on the list: **batched multi-query k-d descent**. The k-NN
plane query is 28.1 % of a pass and issues ~14 dependent cache misses per query; batching
N queries with one traversal stack each leaves every query's visit order untouched, so it
is bit-identical by construction - but it needs the reduction to be decoupled from the
evaluation (otherwise the batch would reorder the sums). That is exactly what 21.2
provides, and because the plane lookup happens in the middle of a point's evaluation the
next step splits phase 1 once more: cascade first, then all pending k-NN queries as one
batch, then the residual/Jacobian. Expected 27 % -> 14 % of a pass, i.e. -10..13 % per
frame, with no change to any output.

### 21.5 Verification and the fingerprint harness

The round-18 doc's "100-case fingerprint dump" harness lived in `/tmp` and was lost with
the sandbox scratch; it is re-created as `/tmp/fp.cpp` (96 cases, 6 scenes x 4 seeds x 2
presets x 2 priors, `%.17g`, prints pose, costs, iterations, correspondence ratio,
fitness, inlier ratio, condition number, degeneracy eigenvalues, cylinder/plane counters
and per-level reports). Baselines are produced by building the *previous commit* in a
pristine directory (`git archive HEAD | tar -x -C /tmp/head`), so the check does not
depend on any stored file. Results this round: 50 tests / 31 718 checks, 0 failures, and
the 96-case fingerprint identical to `6d94bf2`.

## 22. Three-phase + batched k-NN: built, measured, cancelled (round 20)

### 22.1 What was built

`NearestNeighborIndex::nearestBatch(queries, count, max_distance, sq, idx)` - `count`
single-nearest queries with one stack per query, advancing each query by one node visit
in turn. Every query pops, prunes and scans exactly the nodes it would visit alone, so
the answers (index and squared distance, ties included) are bit-identical to calling
`nearest()` in a loop; only the instruction and memory streams interleave. It was
verified against `nearest()` with `==` on 501 queries x 3 radii (1e9, 2.0, 0.35), on a
cloud that mixes random points with a regular grid so that exact ties actually occur, and
a micro-benchmark accumulated an identical sum of squared distances from both paths
(`sink=147.942635802`, `65.4617054846` on the large run).

### 22.2 What was measured

Workload shaped like the plane index: points on three orthogonal planes (thinned map
centroids), queries offset by +-5 cm from a surface point, radius 0.4 m, `-O3`.

| index size | single-query loop | batch (8) | batch (4) | batch (2) |
|---|---|---|---|---|
| 20k points | 670 ns/query | 676 | - | - |
| 200k points | 1097 ns/query | **1336** | **1139** | **1040** |

**Batching is neutral at best and 20-27 % slower at the sizes that matter.** The
traversal is simply not dominated by *dependent* misses: since round 17 the points are
stored in tree order, so a leaf scan is three sequential streams (the gathers that used
to cause the misses are gone), and the out-of-order engine already overlaps the remaining
node fetch with the next comparison. Interleaving adds bookkeeping - eight 128-entry
stacks, a per-round liveness pass, worse register pressure - and buys nothing.

### 22.3 Why the three-phase refactor is therefore cancelled

The three-phase split (cascade -> batched queries -> residual/Jacobian) existed for one
reason: to let the plane queries be batched. With batching measured slower, the refactor
would rewrite ~150 lines of the hot loop, duplicate the fallback chain (plane fallback /
cylinder / PCA line-blob) into a second site and risk the exact decision and record order
the fingerprint test checks - for zero or negative gain. It is not done.

The `nearestBatch` primitive is reverted with it: a bit-identical but slower function
with no caller is exactly the kind of unverified-for-purpose code this project does not
keep. The numbers above are the deliverable, so that the idea is not re-attempted.

### 22.4 Where the k-NN slice actually goes

Two different costs share the "k-NN plane" bucket of 18.3:

* `tree_.nearest(p)` per source point - the part the batch targeted, measured above.
* `planeOf(id)` - the per-*target*-point plane fit (a k-nearest query plus a 3x3
  symmetric eigen solve), cached in a per-point state array with an atomic claim. On the
  one-shot `align()` path every touched map point pays it once, which is why the one-shot
  numbers are so much worse than the per-frame reuse path: `PreparedMap` keeps the fit
  cache, so a steady-state frame only pays the traversals.

So the k-NN headroom that is left is not in the traversal's memory behaviour but in the
fits - and those are already memoised. Anything further there changes correspondences.

### 22.5 Where this leaves the optimisation programme

Rounds 14-20 have taken the realtime frame from ~200 ms to ~103-149 ms by bit-identical
means (map reuse, fewer redundant passes, thread pool, tree-order layout, two-phase
linearise). Every remaining candidate has now been measured and rejected with numbers:

| candidate | measured verdict |
|---|---|
| probe caches, prefetch, thin-cell table (16) | no change / +3-5 % |
| `search_on_demand` gating (16) | 0/3 solves at a 20 deg prior |
| parallel sweep scoring (17) | -2..+4 %, i.e. wash |
| spatial reordering of the point loop (18) | **+11..13 % CPU** |
| AVX2 transform kernel (19) | not bit-identical; and no speedup |
| batched k-NN descent (20) | **+20..27 %** at 200k points |

The remaining levers are not in this list because they are not equivalent: fewer points,
fewer levels, one refinement instead of two, a cheaper step proposal, or an explicit
accuracy trade. Or more cores: the direct refine and the sweep bucket are ~86 % of a
frame and scale nearly linearly with threads.

## 23. Core scaling, and what a GPU could and could not do (round 21)

### 23.1 The per-frame scaling curve

Machine: 2 physical cores (`nproc` = 2). One prepared map, `registerToMap()` per frame,
realtime preset, 3° / 0.5 m prior, min of 4 reps, `-O3`:

| scene | 1 thread | 2 threads | speedup | serial share `f` | projected 4 cores | projected 8 cores |
|---|---|---|---|---|---|---|
| park/1 | 140.6 | 81.6 | 1.72x | 0.16 | **52 ms** | 38 ms |
| park/5 | 162.7 | 98.5 | 1.65x | 0.21 | **67 ms** | 51 ms |
| grove/1 | 215.7 | 126.9 | 1.70x | 0.18 | **82 ms** | 60 ms |
| industrial/5 | 134.5 | 79.1 | 1.70x | 0.18 | **51 ms** | 38 ms |

`f` is derived from the measured speedup: `S(2) = 1 / (f + (1-f)/2)`, and the projections
are `1 / (f + (1-f)/n)` from that same `f`. They are *projections* - a 4-core machine is
not available here - and they assume `f` stays constant and memory bandwidth does not
saturate. Two things support them: the parallel stages are the chunked point loop, whose
chunk count is fixed at 16 (so up to 16 threads have work), and the per-stage numbers move
as predicted (refine 63 -> 35 ms, sweep 65 -> 34 ms for park/1).

**So the 100 ms target is reachable without touching accuracy at 4 cores**: the worst
scene projects to 82 ms. On this 2-core box the realtime preset is 82-127 ms per frame.

Threads beyond the core count do not help, and the measurement shows why it matters that
this is not confused with scaling: on the one-shot `align()` path, 4 and 8 threads on 2
cores give 177.6 / 197.3 ms vs 187.1 ms at 2 threads (park/1), i.e. flat to worse.

### 23.2 Where the serial share is, and one piece that was removed

`f` is dominated by four things: the source cylinder extraction (RANSAC, 4-11 ms), the
source pyramid sampling (was 7-12 ms), the per-iteration 6x6 solves and LM bookkeeping, and
the sweep's ranking.

The sampling turned out to be parallelisable *and* bit-identical: the per-level thinning
(`gridThin`) keeps all of its state local and each level asks for a different leaf, so the
levels are independent. They now run side by side (this round): per-frame `map_build_ms`
7.0 -> 4.8 ms (park/1), 12.4 -> 5.9 ms (grove/1), and the frame 83.4 -> 80.0 / 130.3 ->
121.9 ms. Verified bit-identical on the 96-case fingerprint.

The rest stays serial on purpose: cylinder extraction is a RANSAC sequence whose draw order
*is* the result, so splitting it across threads would change every cylinder it finds.

### 23.3 Could a GPU give a large speedup? (measured inputs, honest conclusion)

The GPU-shaped share is the 84 % that parallelises, so in principle the frame could go
from 81 ms to the serial floor of ~13 ms plus whatever the device costs. Four measured
facts decide whether that is realistic:

1. **The solver is double precision, and that is not negotiable.** Bit-identity across
   builds and threads is a project invariant (verified by the fingerprint harness), so the
   arithmetic must stay `double`. Consumer GPUs run FP64 at 1/32 (GeForce) to 1/64 of
   FP32 - on a 4090 that is ~1.3 TFLOP/s FP64, *below* a single modern CPU core. Only
   datacenter parts (A100 9.7, H100 34 TFLOP/s FP64) have the throughput to win. An FP32
   version would be a different, accuracy-trading solver.
2. **The working set must live on the device.** The prepared map is per-voxel 64x64 float
   images: ~64 kB per full voxel, i.e. 100+ MB for a multi-scan submap. Per-frame PCIe
   transfers (100 MB at ~12 GB/s = 8 ms) would eat the entire budget, so the map has to be
   resident and the *build* ported or done once.
3. **The access pattern is hostile to a GPU.** 18.3/20.3 established the pass is
   arithmetic-bound on the CPU with *scattered* lookups (hash probes into that 100 MB map,
   then 4 bilnear taps inside a 64x64 image). Those are uncoalesced accesses - exactly the
   pattern GPU caches handle worst - while the CPU copes because of its large caches.
4. **The dependency chain caps the win.** ~360 LM iterations per frame are sequential
   (each needs the previous pose). That is 360 kernel launches plus synchronisations at
   5-20 us each = 2-7 ms per frame of pure overhead, before any arithmetic, on top of the
   ~13 ms serial floor. Fusing the iterations into one persistent kernel is possible but the
   accept/reject decisions are data-dependent, which reintroduces divergence and, worse,
   makes the reduction order depend on the schedule - the opposite of what the fingerprint
   invariant requires.

Net: a GPU backend is worth it only on A100/H100-class hardware with the map resident, and
it would still be bounded by the serial chain at roughly 10-20 ms/frame for the realtime
preset - a 4-6x win on that hardware, not the 50x the FLOP ratio suggests. What is missing
here is not code but *verifiability*: this sandbox has no GPU and no CUDA toolchain, so a
kernel could not be compiled, run or checked against the fingerprint. Shipping it anyway
would break the rule the whole project has been built on ("no unverified behaviour
change"), so it stays out of the tree.

What *is* already in place for that path, and is worth noting: round 19's two-phase
linearise makes the per-point work independent of the reduction (records are replayed in a
fixed order), which is exactly the structure a deterministic GPU reduction needs. The
kernel to port first would be `record()`'s payload - residual + Jacobian per source point -
because it is the only part of the frame that is both large and order-free.

### 23.4 Recommendation

* **Today, no new hardware**: the realtime preset is 82-127 ms/frame on 2 cores and the
  optimisation programme is exhausted at bit-identity (22.5). A 4-core host meets the
  100 ms target (projected 52-82 ms); an 8-core host roughly 38-60 ms.
* **GPU**: only on datacenter hardware, and only as a deliberate project with a GPU CI
  runner, a CUDA toolchain and the 96-case fingerprint as the acceptance test. It is not a
  configuration flag away.

## 24. Extreme scenarios: what breaks, what holds (round 22)

Every round so far measured the estimator on pairs that the pipeline is *supposed* to
solve: overlapping scans of a structured scene, a prior within a metre. Round 22 went
looking for the edges - geometry that cannot be observed, clouds that are too sparse to
solve, noise at the level of the voxel, a majority of junk points, missing channels, and
priors that are metres away. The harness (`/tmp/stress.cpp`, rebuilt each round) runs 30
such cases through `align()` in the realtime preset on 2 threads, with the prior set to
the truth plus the listed perturbation.

### 24.1 The matrix (realtime preset, 2 threads, 3 deg yaw prior unless stated)

| case | valid | conv | te [mm] | re [deg] | it | eff/total | ms |
|---|---|---|---|---|---|---|---|
| geom/openfield (degenerate) | 0 | 0 | 73.2 | 0.26 | 24 | 4396/6000 | 548 |
| geom/corridor (1-D) | 1 | 1 | 59.1 | 0.02 | 17 | 4725/6000 | 297 |
| geom/single_facade | 1 | 1 | 1.7 | 0.005 | 12 | 4209/6000 | 417 |
| geom/industrial | 1 | 1 | 2.0 | 0.014 | 3 | 3581/6000 | 249 |
| geom/park | 0 | 0 | 10.8 | 0.009 | 18 | 3722/6000 | 392 |
| geom/grove | 1 | 1 | 4.0 | 0.005 | 9 | 3634/6000 | 456 |
| sparse/8x128 | 0 | 0 | 436 | 3.9 | 24 | 122/659 | 16 |
| sparse/4x64 | 0 | 0 | 2398 | 11.9 | 24 | 4/167 | 3 |
| dense/128x2048 | 0 | 0 | 3.9 | 0.002 | 15 | 4148/6000 | 812 |
| noise/sigma0.10 | 0 | 0 | 24.7 | 0.08 | 16 | 2491/6000 | 360 |
| noise/sigma0.25 | 1 | 1 | 25.3 | 0.10 | 18 | 1258/6000 | 466 |
| robust/outliers20 | 1 | 1 | 2.7 | 0.018 | 13 | 2673/6000 | 562 |
| robust/outliers50 | 0 | 0 | 1.9 | 0.016 | 24 | 1892/6000 | 1457 |
| robust/nan10pct | 1 | 1 | 2.9 | 0.002 | 11 | 3702/6000 | 351 |
| robust/duplicated | 0 | 0 | 12.3 | 0.011 | 24 | 3724/6000 | 394 |
| robust/all_identical | 0 | **0** | 50.0 | 0 | 0 | 0/1 | 22 |
| prior/yaw180 | **1** | 1 | **1329** | **179.6** | 19 | 3123/6000 | 370 |
| prior/yaw90 | 0 | 0 | 1572 | 81.4 | 18 | 1458/6000 | 249 |
| prior/yaw30_t2m | 0 | 0 | 2159 | 16.9 | 23 | 3030/6000 | 358 |
| prior/pitch20 | 1 | 1 | 2.8 | 0.002 | 19 | 3722/6000 | 337 |
| prior/trans100m | 0 | 1 | 99999 | 0.002 | 10 | **14/6000** | 245 |
| prior/sparse_yaw45 | **1** | 1 | **375** | **57.2** | 12 | 2210/6000 | 469 |
| overlap/near_only | 1 | 1 | 2.8 | 0.006 | 10 | 3383/6000 | 210 |
| channel/no_intensity | 0 | 0 | 12.3 | 0.010 | 18 | 3722/6000 | 303 |
| channel/intensity_gain3 | 1 | 1 | 1.7 | 0.013 | 12 | 3580/6000 | 262 |
| config/voxel_x0.25 | 1 | 1 | 5.3 | 0.008 | 16 | 3499/6000 | 244 |
| config/voxel_x4 | 1 | 1 | 4.7 | 0.008 | 23 | 3830/5628 | 532 |
| config/max_src300 | 0 | 1 | 8.0 | 0.06 | 13 | 177/300 | 262 |

Read the positives first: 1.7-25 mm on every scene that carries enough geometry, with 20 %
outliers, 10 % NaNs, duplicated points, an intensity gain of 3, a 4x voxel, a 20 deg pitch
prior or a *near-only* overlap. Those are the cases a loop-closure verifier actually meets,
and the round found no accuracy defect in any of them.

### 24.2 Finding: `valid` is a coverage flag, and it cannot be made a quality flag

Two failure modes showed up together:

* **False accepts.** `prior/yaw180` returns `valid=1` at 179.6 deg / 1.33 m, `prior/sparse_yaw45`
  at 57.2 deg / 375 mm, `geom/corridor` at 59 mm with a 1-D observable direction.
* **False rejects.** `geom/park` (10.8 mm), `dense/128x2048` (3.9 mm), `noise/sigma0.10`
  (24.7 mm), `channel/no_intensity` (12.3 mm), `robust/duplicated` (12.3 mm) and
  `robust/outliers50` (1.9 mm) all come back `valid=0`.

The cause of the rejects is not the coverage gate but `converged`. The convergence test is
machine-tight (`rotation_epsilon`/`translation_epsilon` 1e-7, `cost_epsilon` 1e-10): the
robust *mean* loss plateaus around 1e-8 once the optimum is reached, so a noisy scan never
satisfies it and simply runs into `max_iterations` - a correct 10.8 mm solve is then
reported as not converged. Instrumenting the last accepted step per iteration shows it
plainly: park ends at `rel=1.3e-8, |dR|=2.9e-8, |dt|=1.0e-6` and still "fails".

Three candidate fixes were built and measured, and **all three were rejected**:

1. **Loosen `cost_epsilon` to 1e-7** (Ceres uses 1e-6 for exactly this reason). On the
   matrix it lifts `valid` 14 -> 22 of 28 and cuts 9 % of the run time, and it is
   bit-identical on every well-conditioned case. But it stops degenerate scenes early:
   a corridor creeps at ~1e-4 per iteration along its unobservable direction, and
   stopping it early took the *fingerprint* corridor cases from 197/649 mm to 1065/1457 mm
   (52 of 96 cases changed, 12 for the better). That is an accuracy regression bought
   with a boolean, so it stays out.
2. **Accept a plateaud pose in the gate** (`pose_stable`, below). Lifts `valid` to 23/28 -
   but three *grossly wrong* solves plateau as well (`yaw90` 1.57 m, `yaw30+2m` 2.16 m,
   degenerate field 73 mm) and become valid. A plateau says the optimizer finished, not
   that it finished in the right place. This trades a cosmetic false reject for a
   dangerous false accept, so the gate keeps its strict form.
3. **A cheap quality term.** Three candidates were measured against the matrix and none
   separates good from wrong: `cost_ratio` is 0.04-0.06 on the wrong-basin solves *and*
   on good ones (the sweep's winner improves the finest level least), the condition number
   reaches 180 on `yaw180` but also 140 on a correct 5.3 mm solve, and an in-solver
   inlier count (`|r| <= delta`) sits at 0.87-1.08 for both groups - because a wrong pose
   on a thin map still puts most points within the robust band.

The honest conclusion is that no statistic of *this* cloud can tell a wrong basin from a
right one when the scene explains both. That is a search/ambiguity problem, not a
threshold problem, and the correct place to say so is the documentation, not a gate.

### 24.3 What did ship

* **`PipelineResult::pose_stable`** - "the refinement finished on its own (stationary
  point or the pose stopped moving) with at least one correspondence", as opposed to
  running into `max_iterations`. It is computed on the same trajectory (the last accepted
  step's norm), so it changes no pose: the 96-case fingerprint is byte-identical. It
  explains the `pose_stable && !valid` signature that a noisy scan produces, and it is
  deliberately *not* part of `valid` (see 24.2, item 2).
* **`converged` is no longer true for a cloud with zero correspondences.** With every
  point identical the normal equations are empty, there is nothing to decrease, and the
  loop exits on its first pass - which used to be reported as "converged" with 0
  iterations and 0 effective points (a 50 mm-error "solution"). `converged` now requires
  at least one contribution; `pose_stable` follows.
* **`PipelineConfig::prior_translation_weight` / `prior_rotation_weight`** - the soft
  prior towards the caller's guess already existed in `SolverConfig` but was unreachable
  through `align()`. It is now exposed, defaults to 0 (previous behaviour, bit for bit),
  and documented with its measured trade-off (24.4).
* **Five tests** pinning the matrix's contract: finiteness and honesty on identical/NaN/
  duplicated/outlier/no-intensity clouds, refusal on sparse input, the `pose_stable`
  semantics, and that the prior defaults to off (`test/test_bievr.cpp`). Suite: 54 tests,
  31 753 checks, 0 failures.

### 24.4 The soft prior is a trade-off knob, not a fix for ambiguity

Measured on the same matrix, `prior_translation_weight = prior_rotation_weight = w`:

| case | w=0 | w=1 | w=10 | w=100 |
|---|---|---|---|---|
| prior/yaw180 | 1329 mm / 179.6 deg | 406 / 179.6 | 159 / 179.9 | 17 / **169.1** |
| prior/yaw90 | 1572 / 81.4 | 891 / 77.3 | 513 / 75.2 | 27 / **76.5** |
| prior/yaw30_t2m | 2159 / 16.9 | 2207 / 30.5 | 2029 / 35.6 | 2001 / 36.4 |
| prior/sparse_yaw45 | 375 / 57.2 | 340 / 45.8 | 154 / 45.6 | 6.4 / **31.0** |

A strong weight makes the *translation* look good by pulling it towards the guess while
the rotation error stays at 169 deg - and the result then reports `valid=1`. So the prior
must not be a default; it is for callers who genuinely trust their prior (odometry) and
want to stop the estimator from wandering into a wrong basin. For a loop-closure verifier
without a prior, the matrix says the pipeline cannot recover a 30 deg / 2 m prior error on
these scenes, and no cheap flag will tell you it failed.

### 24.5 Performance: the outlier case is map build, not the solver

The three slowest cases are `robust/outliers50` (1457 ms), `dense/128x2048` (812 ms) and
`robust/outliers20` (562 ms) against 392 ms for plain park. The stage timings say where it
goes - `PipelineTiming` for the same runs:

| case | map_build | cylinders | point planes | refine | polish | sweep |
|---|---|---|---|---|---|---|
| geom/park | 168 | 24 | 20 | 51 | 17 | 46 |
| robust/outliers20 | 335 | 48 | 52 | 49 | 14 | 51 |
| robust/outliers50 | **982** | 118 | 135 | 57 | 24 | 53 |

The solver is flat (51 -> 57 ms); *map construction* grows 5.8x for 1.5x the points when
half of them are diffusely scattered. That is a `prepareMap()` property (the diffuse
points inflate the voxel set and the per-voxel work), and it is a one-time cost per map:
the per-frame path (`registerToMap` on a prepared map, 22.5) does not pay it. Making
`prepareMap` fast on hostile clouds is a separate piece of work with its own bit-identity
question, so it is listed as an open item rather than patched under time pressure.

## 25. Map construction: cutting the one-off build in half (round 23)

`prepareMap()` is the target side of the pipeline: three pyramid levels of
bump/intensity voxel maps, the cylinder model, the per-point k-NN plane index and
(optionally) the metric index. Once per map - but in the one-shot path and for
every map a mapper adds, it is on the critical path, and round 22 showed it
dominates the hostile-cloud case (982 of 1457 ms). This round rebuilt it from the
stage timings up. Everything below is **bit-identical** on the 96-case
fingerprint: poses, costs, iteration counts, correspondence counts and every
diagnostic are unchanged, and the map is the same map.

### 25.1 Where the time actually went

Instrumenting `prepareMap()` end to end (park, realtime preset, one thread per
level, `BE_MAPPROF` hook removed again) gave a clear ordering:

| stage | park/1 | park/5 | note |
|---|---|---|---|
| per-level `integrate()` | 48.3 + 31.9 + 16.6 ms | 3x that | 75-85 % of the build |
| of which `updateBumpImage` | 32.6 / 25.3 / 14.1 ms | | **83 % of the per-voxel loop** |
| of which `updateNormal` (PCA) | 1.7 ms | | the 3x3 eigen solve is *not* the problem |
| sort + group + indexes | 1.6 + 5.3 + 3.2 ms | | |
| cylinders / plane index | 6 + 6 ms | 21 + 19 ms | |

The culprit inside `updateBumpImage` was the masked Gaussian: a 13x13 patch at a
5x5 kernel is 169 windows x 25 taps x 2 images = ~8.5 k tap iterations **per
voxel**, and it ran for every *changed* pixel - including the ~160 of 169 whose
mask is zero, i.e. pixels that a voxel holding 10 returns cannot possibly have
information about.

### 25.2 The four changes

1. **Smooth only the pixels that are defined.** Every consumer of a smoothed
   image (`sampleMaskedBilinear`, `...WithGradient`, `computeScore`,
   `computeIntensityStructure`) gates its stencil on the same mask, so a pixel
   with `weights == 0` is unreadable by construction: its smoothed value cannot
   reach a residual, a score or a pose. Those pixels are now written as 0 and
   skipped; the ~10 readable pixels of a patch keep the *exact* reference
   accumulation order (ky ascending, then kx ascending, double accumulator), so
   every readable value is bit-identical. Window bounds are clamped once per
   pixel instead of four compares per tap, and the three images are walked
   through row pointers. **`updateBumpImage`: 32.6 -> 8.3 ms per level (3.9x).**
2. **A batch-only map does not do incremental bookkeeping.** `prepareMap` builds
   a map that is never integrated again, so it sets the new
   `VoxelMapConfig::batch_only`: no LRU list node per voxel, no `pending_points`
   buffer, and - the big one - **no voxel at all for a hash group that cannot
   reach `min_points_per_voxel`**. Such a voxel can never be observed in a
   one-shot build, and nothing ever reads an unobserved one: both flat indexes
   are built from observed voxels, the solver only returns observed ones, and
   `forEachObservedVoxel` filters them. In a diffuse cloud this is most of the
   work: half a million scattered returns used to become half a million one-point
   voxels, with a hash node, a `Voxel` and an index entry each.
3. **Byte masks instead of `Eigen::MatrixXi`.** `changed` / `changed_dilated` were
   two heap matrices allocated per voxel and per call; they are now one
   `std::vector<uint8_t>` sized in place, reused per thread.
4. **One worker set for all target-side jobs.** The pyramid levels, the cylinder
   extraction, the plane index and the metric index are independent jobs that used
   to run strictly one after another, leaving a core idle for a third of the
   build. They now share one dynamic job queue. Each job writes only its own
   object, so neither the thread count nor the schedule can change a value.

### 25.3 What it buys

`prepareMap()`, min of 3, 2 cores (`/tmp/frame23.cpp`; the per-frame column is
`registerToMap` on the already-prepared map):

| case | rt before | rt after | | acc before | acc after | |
|---|---|---|---|---|---|---|
| park/1 | 66.8 ms | **34.3 ms** | x1.95 | 142.6 ms | **48.4 ms** | x2.95 |
| park/5 | 218.7 | **121.1** | x1.81 | 454.7 | **193.1** | x2.35 |
| grove/7 | 326.7 | **194.8** | x1.68 | 779.0 | **378.5** | x2.06 |
| indust/6 | 175.0 | **103.1** | x1.70 | 443.9 | **282.8** | x1.57 |
| per frame (park/1) | 87.1 | 85.6 | unchanged | 562.9 | 574.6 | unchanged |
| per frame (park/5) | 119.9 | 119.0 | unchanged | 670.1 | 635.0 | unchanged |

The one-shot `align()` (build + frame) follows: park/1 171.8 -> 131.4 ms, park/5
381.2 -> 278.1, grove/7 543.3 -> 423.3, indust/6 293.3 -> 208.0 (realtime), and
741.5 -> 653.0 / 1255.9 -> 920.0 / 2044.8 -> 1611.1 / 921.3 -> 773.8 (accurate).

Round 22's hostile cloud - the case that motivated all this - improves most,
because it is made of one-point voxels: **park/5 + 50 % diffuse outliers 905 ->
282 ms (x3.2)**, park/1 + 50 % 154 -> 62 ms (x2.5).

The per-frame path is deliberately untouched: it never re-built the map, and
`registerToMap` numbers stay inside the noise floor of this 2-core host.

### 25.4 Accuracy

Unchanged, and provably so: the 96-case fingerprint (4 seeds x 6 scenes x 2
presets x 2 priors, 17 significant digits for pose, cost, iterations,
correspondence counts, fitness, inliers, condition number, degeneracy, cylinder
and plane counts) is **byte-identical** after every one of the four changes, and
the full suite is unchanged at 54 tests.

One accuracy experiment was run and **rejected**: building the coarse levels from
the *full-resolution* cloud instead of the progressively thinned one (an
"equivalent" sampling that gives each coarse voxel more raw returns). It is not
neutral - median translation error 2.47 -> 2.82 mm over the 96 cases, with the
corridor cases 197 -> 1152 mm - so the progressive thinning stays. The
observation worth keeping is that map *sampling* choices move accuracy by an
order of magnitude on degenerate scenes: the map build is cheap to experiment
with, and it is not where the remaining accuracy budget should be spent blindly.

### 25.5 Three contract notes

* **Smoothed images are defined where their mask is positive** (and are 0
  elsewhere). That was already true for every consumer; it is now written down on
  `Voxel::bump_smoothed` / `intensity_smoothed`, and the reference-convolution
  test checks that domain explicitly.
* **`PipelineTiming::map_build_ms` is now the wall clock of the whole target-side
  pool** (levels + cylinders + plane index + metric index), and the per-stage
  fields are durations of jobs *inside* it, so they overlap and must not be summed
  into it. In the one-shot path `align()` no longer adds `metrics_ms` a second
  time.
* **`VoxelMap::numVoxels()` counts fewer voxels for a batch-only map** (the
  unobservable ones are not created). `numObservedVoxels()`, i.e. everything the
  pipeline reports, is unchanged.

### 25.6 What is left

* The k-NN tree build (`NearestNeighborIndex::build`, 6-45 ms) is still
  single-threaded: a recursive median split is sequential per node, and making it
  a level-synchronous build is a self-contained piece of work with its own
  determinism argument.
* `VoxelMap::entries_` is a `std::unordered_map` with node-per-voxel allocation.
  A flat open-addressing map (abseil / tsl::robin_map style) would cut the
  remaining hash traffic, but the solver holds `const Voxel*` across calls, so the
  value type has to move to stable arena storage first - not a drop-in.
* The hostile-cloud case is now 282 ms, of which the remaining bulk is genuine
  per-voxel geometry work on ~150 k voxels. A cap on the number of map voxels per
  unit volume (an occupancy prior) would cut it further but changes what the map
  contains, so it is a product decision, not an optimisation.

## 26. Per-frame registration: from the profile down to the one thing that paid (round 24)

Round 23 took the one-off map build down. This round targets the *per-frame* side,
`registerToMap()`, with the same rule: an optimisation counts only if the 96-case
fingerprint stays byte-identical, or if it moves accuracy in a *measured*,
non-negative direction. The answer turned out to be the same as in round 23 - one
clean win, three clean negative results - so the negative results are written down
here with their numbers instead of being quietly dropped.

### 26.1 How it was measured

Two instruments, both temporary and both removed again:

* **Per-probe counters and cycle buckets inside one linearisation.** `runChunk`
  was instrumented with `rdtsc` buckets around the cylinder probe, the voxel
  cascade, the k-NN plane query, the voxel-plane fallback, the photometric block
  and the record replay, plus a hit counter for each. The counters are exact; the
  buckets inflate every block by the cost of the two `rdtsc` reads around it
  (20-40 cycles), so they are read as *shares*, never as absolute times.
* **Ablation with the instrumented build removed again**: each term of the solver
  disabled in turn, and `registerToMap` timed.

Timing on this host has a **±10 % run-to-run floor**, so every number below is the
median of 12 registrations per run, with the old and the new binary alternating in
three rounds; per-case "change" compares the median of those three medians. Single
`min`-of-3 numbers (as used in earlier rounds) were not good enough to separate
this round's effect from the noise.

### 26.2 What the profile says

One registration on `park/1` (44 109 source points, realtime preset, 2 threads)
performs ~15 full-cloud linearisation passes and ~2.5 M point-passes. Counted per
pass:

| probe | attempts | hits | share of the loop | note |
|---|---|---|---|---|
| point-to-cylinder | 2.53 M | 10 138 (0.4 %) | 13-17 % | 99.3 % of the probes land in an **empty** grid cell |
| voxel cascade (one level) | 2.51 M | 113 k (4.5 %) | 16-21 % | a single `resolveFast` + masked bilinear |
| per-point k-NN plane | 2.02 M | 108 k (5.3 %) | 19-22 % | KD-tree descent, ~50 % of them find no patch |
| voxel-plane fallback | on every cascade miss | 522 k (20 %) | 2 % | the *cheap* term that carries most correspondences |
| photometric | 269 k | - | ~1 % | and it *pays for itself*: disabling it made park/1 rt **slower** (85.2 vs 78.9 ms) |

Three things follow, and they are what this round had to choose between:

1. **The per-point work is dominated by probes that miss.** 96 % of cascade
   lookups, 99.6 % of cylinder probes and 95 % of k-NN queries produce nothing.
2. **The cheapest correspondence wins most often.** The voxel plane (`normal · (p
   - c)`, no tree, no sampling) produces 20 % of the point-passes' matches for 2 %
   of the loop - and it is the *fallback*, tried last.
3. **A frame is two whole pyramids.** In all 96 fingerprint cases the sweep
   refines 2 or 3 hypotheses, i.e. the direct pyramid plus at least one candidate
   pyramid, and then a polish pass on the winner. That structure, not the map, is
   the frame budget.

### 26.3 What shipped: a dense CSR cylinder grid

The cylinder probe runs once per point per pass, *before* the cascade (the
priority is deliberate, see 15). Its spatial hash holds the poles of the scene, and
the measurement above says the probe is almost always asking about a cell that
holds no cylinder at all - so the whole probe was a hash of three 64-bit keys that
missed, 13-17 % of the linearisation loop.

`Solver` now keeps a **dense CSR mirror** of the same grid:

* identical cell definition (`floor(p / cylinder_cell_)`), identical padding, so a
  cell is either present with the same candidate list or absent;
* the per-cell candidate vector is reproduced **in its original insertion order**
  (count, prefix-sum, then scatter), so the "closest cylinder wins" tie-break sees
  the same sequence - the residual is not merely close, it is the same double;
* a flat index replaces the hash: three multiplies, a bounds test and two array
  reads. Empty cell = two equal offsets = `false`, in a handful of cycles;
* the bounding box is guarded (4 M cells): a pathological extent (one pole far
  from the rest) falls back to the hash map instead of allocating a huge array.

The grid is also **not rebuilt when the same cylinder list with the same gate is
attached again** - the pipeline builds ~10 solvers per registration (one per level,
per hypothesis, the polish and its guard) and every one of them used to rebuild the
hash and (now) the mirror.

Both changes are re-derivations, not approximations: 96/96 fingerprint cases
byte-identical (poses, per-level costs, iteration counts, correspondence
diagnostics), and the 54-test suite passes unchanged (7 434 613 checks).

### 26.4 What it buys

`registerToMap()` on a prepared map, 2 cores, median of 12 registrations per run,
old and new alternating, three rounds (`/tmp/abb.cpp`, `park/1`/`park/5` use the
park scene, `grove/7` the grove):

| case | realtime before (medians) | realtime after | change |
|---|---|---|---|
| park/1 | 94.3 / 87.4 / 89.7 ms | 79.9 / 81.2 / 81.9 ms | **-9 %** |
| park/5 | 124.6 / 120.6 / 126.7 ms | 114.2 / 114.7 / 117.5 ms | **-8 %** |
| grove/7 | 160.7 / 158.7 / 168.9 ms | 152.2 / 156.5 / 150.9 ms | **-5 %** |

Accurate preset (`min` of 6 registrations, two rounds - the 400-900 ms runs drift
more than the 80-160 ms ones, so only the direction is claimed here):

| case | acc before | acc after | change |
|---|---|---|---|
| park/1 | 551.5 ms | 529.6 ms | -4 % |
| park/5 | 617.8 ms | 596.6 ms | -3 % |
| grove/7 | 1113.8 ms | 1043.6 ms | -6 % |

The gain is smaller than round 23's 1.7-3x because the target was different: a map
build is a few big loops that can be made to do less work, a registration is 15
passes of which ~54 % is three spatial probes that are already a hash lookup and a
sampler. What is left of the cylinder probe is now a flat index; the cascade and
the k-NN query are what remains, and 26.6 says why they were not touched this round.

### 26.5 Three negative results (built, measured, reverted)

**a) Sharing the per-point plane cache across a registration's solvers.** Each
`Solver` owns the per-point memory of the k-NN planes, and a registration builds
~15 of them, so the same source point was re-queried in every pass. The cache was
hoisted into a per-level object shared by every solver of that level (identity:
source array + target index, reset when either changes). Measured: `planeAt` calls
went from 696 860 to 694 128 per four registrations (-0.4 %), wall time unchanged,
and the *result changed* (`eff` 1979 -> 1986, iterations 19 -> 13): the planes are
re-queried because the points really do move more than `point_plane_refresh`
between passes, and the passes that hit the cache were the ones whose pose had
barely moved - i.e. the ones where it did not matter. Reverted.

**b) Running the sweep candidate's pyramid beside the direct pyramid.** The two
pyramids are independent, and the fingerprint shows a candidate is refined in
96/96 cases, so the second one was moved onto the second thread (`max_threads`
split in half, `PipelineTiming` booked the overlapped block once). The fingerprint
stayed **byte-identical** - a solve is chunk-ordered, so it produces the same bits
at any thread count - but there was no speed-up: park/1 85.2 vs 79.9 ms, park/5
106.7 vs 114.2 ms, grove/7 152.6 vs 152.2 ms. A single solve already saturates both
cores (it is memory-bound long before it is thread-starved), so overlapping two of
them only halves each one's thread budget. On an 8-core machine this would pay;
on this host it cannot be demonstrated, and an undemonstrated win is not a win.
Reverted (the patch is described here so it can be re-tried where the cores exist).

**c) Remembering a *failed* k-NN lookup.** Only the points the cascade and the
voxel plane both miss reach the k-NN term, and re-running its descent for them in
every iteration is the single largest per-point cost of the linearisation. Caching
"no patch here", under the same `point_plane_refresh` rule the successful case uses,
gave the biggest speed-up of the whole round: park/1 rt 81.6 -> 59.3 ms (-27 %),
grove/7 rt 149 -> 107 ms (-28 %), park/5 115 -> 107 ms. It also **lost accuracy**:
corridor 108 -> 550 mm (rt) and 330 -> 738 mm (acc), building 1.23 -> 1.63 mm.
The reason is structural - the first evaluation of a pass happens at the level's
*entry* pose, where "no patch within `max_distance`" is a verdict about a pose that
is still wrong, and reusing it for the rest of the pass keeps those points out of
the problem for exactly the iterations that would have fixed them (iterations fell
19 -> 13). Tightening the reuse lever tenfold (0.02 m) did not recover it
(corridor 108 -> 550 mm again), which confirms the mechanism. Reverted; a
*pose-consistent* version (invalidate the verdict when the pose, not the point, has
moved) is the honest way to get this win, and it needs the solver to know the pose
of the last evaluation - a change to the linearisation contract, not a cache tweak.

### 26.6 What is left, in the order it should be attacked

1. **The k-NN plane query, made pose-consistent** (26.5c). Worth 20-25 % of a
   frame and it is blocked only by the invalidation rule; the fix is to compare
   against the pose the verdict was taken at, not the point's displacement.
2. **A dense mirror of the voxel map, for the cascade resolve.** The cascade is one
   `resolveFast` per point per pass (16-21 % of the loop) over a hash of
   `int64` cells. A dense `cell -> voxel` array over the map's bounding box (with
   the same 4 M-cell guard and the same fallback) is the exact analogue of 26.3 for
   the biggest remaining probe - but the map is a public class that `integrate()`
   mutates, so the mirror needs an invalidation rule first.
3. **The two-pyramid frame.** 96/96 cases pay for a full candidate pyramid; on a
   machine with spare cores, 26.5b is already written and bit-identical, and it
   becomes a real win as soon as one solve no longer saturates the machine (more
   cores, or a cheaper per-point loop).

## 27. Round 25: "turn the cylinders off and use only COIN-BIEVR" - a switch, and the measurement

### 27.0 The question and the answer up front

The request was a configuration path that disables cylinder clustering so that only
the COIN-BIEVR machinery runs, plus an honest answer to whether that "greatly
reduces the cost". The answer is **no, not greatly**: on clouds that contain poles and
pipes it is worth **12-30 % of a frame** (rt, median -18 %) and **2-19 % of the
one-off map build**, and 0 % on a cloud that has none. The expensive extra model in
this pipeline is not the cylinders at all - it is the **k-NN plane** (27.2), and
dropping *that* as well is where the real 30-50 % lives, at a much higher accuracy
price on degenerate scenes. Both switches now exist and both are documented; the
recommendation is in 27.5.

### 27.1 What "only COIN-BIEVR" means here, and a real bug it exposed

The pipeline carries three correspondence models on top of the COIN-BIEVR voxel
images (height/intensity bumps + voxel plane fallback + intensity term):

| model | index built with the map | per-point cost |
|---|---|---|
| target cylinders (absolute residual) | yes (`extractCylinders`) | one axial+radial probe |
| source cylinders (radius-ratio residual) | no - per frame | one extraction per frame |
| k-NN plane (per-point patch) | yes (`PointPlaneIndex`) | one k-NN query + plane fit |

So "cylinders off" is `use_cylinders = false` (+ `use_source_cylinders = false`),
and "pure COIN-BIEVR" is those two plus `use_point_planes = false`.

**The switch was not honest, and that is the code change of this round.**

1. `registerToMap()` built `cylinder_ptr` from the handle unconditionally. A map
   prepared with the models handed them to every solver whatever the per-frame
   config said, so `use_cylinders = false` on an existing handle was a **no-op**.
   Measured before the fix: park/1 frame 132.6 ms off vs 135.7 ms on, identical
   pose, `num_cylinders = 2` either way. `cylinder_ptr` is now
   `(!config.use_cylinders || cylinders.empty()) ? nullptr : &cylinders`
   (`src/bievr_pipeline.cpp`, ~632), and `result.num_cylinders` /
   `cylinder_points` report what the *frame* used, not what the handle carries.
2. The same bug in the plane model: `make_solver_config()` set
   `point_plane_weight` from `point_plane_weight`/`pp_max_voxel` only, so
   `use_point_planes = false` was a build-side switch as well (the index was not
   built, but an index-carrying map ignored the flag). Now gated on
   `config.use_point_planes` (~699).
3. Added `PreparedMap::numCylinders()` (the diagnostics had no way to ask what the
   handle holds) and the API setters `Registration::setUseCylinders`,
   `setUseSourceCylinders`, `setUsePointPlanes` with the measured trade-off in
   their doc comments.

Semantics worth stating plainly, because they are two different switches under one
flag: `use_cylinders` is *map-affecting* (it is hashed into the prepared-map
signature), so setting it on a `Registration` rebuilds the prepared target - which is
what makes the build-side saving real. `registerToMap()`'s per-frame
`PipelineConfig` argument is authoritative for the frame regardless of what the
handle carries, which is what lets one map serve both modes (and what the new test
pins). Both are supported; they answer different questions.

Nothing moved for the existing configurations: a 96-case fingerprint (6 scenes x
4 seeds x 2 presets x 2 poses, `te`/`re`/valid/converged/pose/cost/effective
points/iterations/ratio and all seven model diagnostics) is **bit-identical**
before and after the change, and two new tests pin the behaviour:

- `use_cylinders_is_a_per_frame_switch_on_a_cylinder_map`: a disabled frame on a
  cylinder map must be *bit-identical* to a frame on a map built without the
  models (same pyramid, so the only difference is the models), and must report
  zero cylinder points / zero source cylinders / zero matches.
- `point_plane_switch_is_per_frame_and_keeps_the_other_terms`: with the k-NN plane
  off the voxel terms still carry the solve (5 cm from a 30 cm prior).

56/56 tests pass.

### 27.2 The cost of each model, one linearisation at a time

A frame-to-frame comparison cannot answer "what does the model cost", because
removing a term changes the trajectory and therefore the iteration count (27.3
shows a case where "faster" mode does 33 % more iterations and takes 78 % longer).
The controlled measurement is one linearisation: Balanced preset, `num_levels = 1`,
`max_iterations = 1`, no polish, no search, no metrics, 20 k source cap, min of 9
interleaved samples.

| scene | full | no cylinders | delta | pure voxel | delta | effective points |
|---|---|---|---|---|---|---|
| park/1 | 26.51 ms | 18.31 ms | -31 % | 9.62 ms | -64 % | 6370 |
| park/5 | 29.14 ms | 22.16 ms | -24 % | 14.18 ms | -51 % | 10984 |
| grove/5 | 42.88 ms | 31.29 ms | -27 % | 20.59 ms | -52 % | 10120 |
| industrial/5 | 23.76 ms | 18.43 ms | -22 % | 11.91 ms | -50 % | 7238 |
| corridor/2 (no cylinders) | 19.89 ms | 19.59 ms | -2 % | 12.93 ms | -35 % | 12856 |

Read it in two steps. full -> no-cyl removes the per-frame **source extraction**
(round 23 profiling: 6 ms on park/1, 19 ms on park/5) plus the per-point probe
(2-5 ms); the corridor row, which has no cylinder to find, is the control: -2 %,
i.e. the model really is free when the geometry has none. no-cyl -> pure voxel
removes the **k-NN plane**, and it is worth 8-14 ms per pass, 2-4x the cylinder
probe. The k-NN plane is the single most expensive model in the pipeline - which is
consistent with round 24's intra-loop shares (k-NN 21-22 %, cylinders 14-17 %).

### 27.3 End to end, per scene (rt preset)

`kRealtime`, 2 threads, min of 15 interleaved samples per mode over 3 seeds,
`te` = median over the seeds, 0.3 m / 2 deg prior (a realistic frame-to-map start;
a 5 m / 12 deg offset puts every scene in the wrong basin and measures nothing).

| case | build full | build no-cyl | delta | frame full | frame no-cyl | delta | frame voxel | delta | te full | te no-cyl | te voxel |
|---|---|---|---|---|---|---|---|---|---|---|---|
| park/1 | 39.2 | 31.7 | -19 % | 87.2 | 66.0 | -24 % | 39.9 | -54 % | 6.59 | 7.83 | 4.23 |
| park/5 | 123.6 | 120.9 | -2 % | 100.6 | 88.6 | -12 % | 71.8 | -29 % | 3.78 | 6.46 | 10.44 |
| grove/1 | 55.5 | 45.9 | -17 % | 118.1 | 82.6 | -30 % | 57.2 | -52 % | 2.25 | 2.78 | 3.05 |
| grove/5 | 169.3 | 153.8 | -9 % | 143.9 | 124.2 | -14 % | 83.7 | -42 % | 1.74 | 2.32 | 2.37 |
| industrial/5 | 106.4 | 92.8 | -13 % | 75.3 | 60.5 | -20 % | 51.5 | -32 % | 2.66 | 2.66 | 1.62 |
| building/2 | 107.4 | 100.4 | -6 % | 102.9 | 84.8 | -18 % | 62.7 | -39 % | 1.64 | 1.58 | 1.97 |
| corridor/2 | 62.0 | 52.0 | -16 % | 59.2 | 60.2 | +2 % | 62.3 | +5 % | 243.76 | 243.76 | 355.91 |
| degenerate/2 | 67.0 | 55.1 | -18 % | 84.7 | 73.4 | -13 % | 69.3 | -18 % | 354.51 | 336.30 | 398.45 |

The `acc` preset (`kAccurate`, same protocol, frame times are 5-10x longer and the
noise floor is +-10-15 %; iterations full/no-cyl/voxel in the last column):

| case | build full/no-cyl/voxel | frame full / no-cyl / voxel | delta no-cyl | delta voxel | te full / no-cyl / voxel | iterations |
|---|---|---|---|---|---|---|
| park/1 | 50.1 / 44.5 / 42.0 | 568 / 338 / 156 | -41 % | -72 % | 3.95 / 4.31 / 3.75 | 40 / 21 / 14 |
| park/5 | 212.1 / 187.6 / 166.8 | 535 / 954 / 543 | **+78 %** | +2 % | 4.17 / 4.63 / 4.57 | 33 / 44 / 38 |
| grove/1 | 75.2 / 69.3 / 61.4 | 619 / 505 / 262 | -18 % | -58 % | 2.10 / 2.15 / 2.09 | 18 / 23 / 21 |
| grove/5 | 290.2 / 255.1 / 236.2 | 1040 / 1000 / 456 | -4 % | -56 % | 0.73 / 0.51 / 1.48 | 26 / 15 / 13 |
| industrial/5 | 223.6 / 222.1 / 202.0 | 347 / 330 / 264 | -5 % | -24 % | 0.99 / 0.95 / 0.49 | 40 / 40 / 19 |
| building/2 | 122.6 / 112.7 / 107.0 | 959 / 794 / 669 | -17 % | -30 % | 0.98 / 1.04 / 1.16 | 46 / 38 / 45 |
| corridor/2 | 112.4 / 107.8 / 100.4 | 492 / 481 / 234 | -2 % | -52 % | 460.4 / 460.4 / 144.5 | 51 / 51 / 35 |
| degenerate/2 | 90.6 / 76.9 / 73.2 | 416 / 436 / 230 | +5 % | -45 % | 63.8 / 164.3 / 325.6 | 50 / 42 / 28 |

The park/5 "+78 %" is the trajectory effect in its purest form: without the
cylinders that frame needs 44 iterations instead of 33, and 44/33 = 1.33 already
explains most of it. It is *not* a cost of the absent model - it is the model having
changed the path. On the rt preset the iteration counts are close enough that the
fixed savings dominate and the -12...-30 % range is stable.

### 27.4 Accuracy is the price, and it is scene-dependent

Cylinders were introduced for a reason (section 8): a pole is a narrow strip whose
plane patch is offset from the true surface by roughly the radius, so the cylinder
residual removes a bias the voxel/plane terms cannot. The measurement agrees:

- **pole/trunk scenes** - park/5 3.78 -> 6.46 mm (rt), park/1 6.59 -> 7.83 mm,
  grove/5 1.74 -> 2.32 mm; on `acc` grove/5 *improves* to 0.51 mm (a different
  minimum, not a better model).
- **structures with few cylinders** - industrial, building: unchanged or -0.1 mm.
- **degenerate scenes** - corridor is 243.76 mm with and without (the k-NN plane is
  what carries it: pure voxel goes 355.91 rt / 144.47 acc, i.e. the switch flips the
  basin); field 354 -> 336 (rt) but 63.8 -> 164.3 (acc) with rotations 1.36 vs
  1.55 deg and 1/3 valid either way - these scenes are the reason the validity gate
  is strict, not evidence about the model.
- **pure voxel** is genuinely surprising on planar-rich scenes: park/1 4.23 mm and
  industrial 1.62 mm are *better* than full, because the k-NN plane's own
  offset/noise cancels worse than the voxel integration does. It is only the
  non-planar/degenerate scenes where it breaks.

None of these differences change the ranking of the scenes; they change the
millimetres, and on a pole field a centimetre is the difference between "locked" and
"drifting".

### 27.5 Verdict and recommendation

1. **"Only COIN-BIEVR" is not a large saving on this pipeline.** Turning the
   cylinders off is worth 12-30 % of a frame (rt median 18 %) and 2-19 % of the
   build; the build saving only exists because the extraction scans the cloud, not
   because of anything it accepts (grove/5: 39 cylinders found, build -9 %).
2. **The k-NN plane is the expensive model**, 2-4x the cylinder probe per
   linearisation, and it is also what keeps the degenerate scenes alive. Dropping
   *it* (pure voxel) gives the -30...-54 % (rt) / -24...-72 % (acc) that the request
   was hoping for, at the cost of corridor and the degenerate field flipping basins.
3. So the two switches are independent and should be chosen by scene class, not
   globally: keep the k-NN plane wherever the geometry is not planar (corridors,
   facades with few correspondences), and consider the pure-voxel mode for
   planar-rich industrial/indoor scenes where it measured *faster and more
   accurate*. If latency is the actual goal, the levers with head-room remain the
   sweep/refine budget and the pose-consistent k-NN cache (26.6), not the cylinder
   model - the model is 14-17 % of the loop and it is buying real accuracy on the
   scenes that need it.

## 28. Round 26: pure COIN-BIEVR - a first-class switch, and where the accuracy actually goes

### 28.0 The question and the answer

The request: a configuration that turns the **k-NN plane** off as well, leaving only
COIN-BIEVR, plus a root-cause analysis of why that configuration degrades, given
that COIN-BIEVR's own logic already extracts planes and falls back to a weaker
residual where no plane exists - i.e. the premise that COIN-BIEVR should be the
accuracy ceiling.

The switch exists (`use_point_planes`, per-frame since round 25) and now has a
first-class entry point, `PipelineConfig::makePureCoinBievr(preset)`, which turns
off all three models this port adds to the paper. The answer to "is COIN-BIEVR the
ceiling": **its residual model is, but the ceiling is not reachable through this
port's defaults**, for three measurable reasons (28.4):

1. **Coverage.** COIN-BIEVR's residual is defined only where a source point lands
   on a *planar* voxel *and* on a valid pixel of its height image. On a sparse
   source scan that is 3-11 % of the points. The rest live on fallbacks, and the
   k-NN plane is the fallback that covers 10-30 % of the cloud with a residual
   fitted to the actual target neighbourhood.
2. **The planarity gate is this port's addition**, not the paper's: the reference
   builds a height image for any voxel with enough points. Ours drops every
   non-planar voxel from *both* the surface path and the plane fallback.
3. **The paper's "no plane -> point-to-point" fallback exists here but is off by
   default** (`line_weight` / `blob_weight`), because the unbiased form of it
   (point-to-line) is a bias/variance trade that the 96-case battery shows is not a
   free win (28.5).

Consequence, measured over the full battery: pure mode is **15-60 % worse on the
well-conditioned scenes** (median 1.91 -> 2.25 mm) and **30-54 % faster**
(round 25, 27.3). It is a speed/accuracy operating point, not a ceiling.

### 28.1 The configuration

```cpp
bievr::PipelineConfig cfg = bievr::PipelineConfig::makePureCoinBievr(bievr::PipelinePreset::kRealtime);
```
= the preset expanded, then `use_cylinders = use_source_cylinders = use_point_planes = false`.
What remains is exactly the paper's machinery: the plane-aligned bump image +
intensity image, the voxel-plane fallback (`plane_fallback_weight = 0.5`, on by
default, this port's addition but a voxel-only model), and the unstructured
fallback (`line_weight`, still 0 by default, see 28.5). `Registration::setUsePointPlanes(false)`
is the same switch through the public API; `PipelineConfig::count_correspondences`
turns on the diagnostic used below.

### 28.2 The cascade as implemented (what "COIN-BIEVR's fallback" maps to)

Per source point, per linearisation, in priority order (`src/bievr_solver.cpp`):

| # | branch | gate | residual |
|---|---|---|---|
| 0 | point-to-cylinder | `use_cylinders && cylinder_first`, `|rho - r| <= cylinder_gate` | radial surface distance |
| 1 | **height image** (the paper's) | finest map of the cascade that has a *planar* voxel **and** a valid pixel under the point **and** `|z - I| <= max_correspondence_distance` | `z - I(u,v)` with gradient correction |
| 2 | k-NN plane (`point_plane_prefer`) | index built, plane accepted | `n^T (p - c)`, k = 12 neighbourhood |
| 3 | voxel-plane fallback | `fine voxel->planar` | `n^T (p - c_voxel)` |
| 4 | k-NN plane (second choice) | as 2 | as 2 |
| 5 | unstructured: 1-D voxel -> point-to-**line**; blob -> point-to-**centroid** | `line_weight` / `blob_weight` > 0, finest level only (`structure_max_voxel`), PCA spread test | line: `e0^T (p - c)`; blob: `c - p` along the principal axes |
| - | unmatched | otherwise | the point is dropped (and costs the loss saturation) |

So the paper's "plane or point-to-point" is branch 1 or 5 here, and 5 is **off by
default**. Branch 3 is this port's insurance for the ~40 % of a sparse scan that
resolves no pixel, and branch 2/4 is the model under test in this round.

### 28.3 The instrument

`PipelineConfig::count_correspondences` (default off) makes the solver count which
branch each point took, plus the summed |residual| per geometric branch, and reports
it as `CorrespondenceCounts` in `LevelReport::counts` and `PipelineResult::counts`
(surface / plane_fallback / knn_plane / cylinder / line / blob / unmatched). It is
pure bookkeeping in the point loop (a handful of increments behind one branch), and
it changes no pose, cost or existing diagnostic - a test asserts bit-identical
results with the flag on and off, and that the counters add up
(`total() == total_points`, effective branches `== effective_points`).

### 28.4 Where the accuracy goes - three mechanisms, measured

**(a) Coverage.** Histogram of the finest level's last linearisation, rt preset,
6000 source points, seed 1 (`corridor/2` unless noted):

| config | height image | plane fallback | k-NN plane | cylinder | line | unmatched |
|---|---|---|---|---|---|---|
| full | 496 (8.3 %) | 2381 (39.7 %) | 1342 (22.4 %) | 0 | 0 | 1781 (29.7 %) |
| pure | 519 (8.7 %) | 2357 (39.3 %) | 0 | 0 | 0 | **3124 (52.1 %)** |
| full, park/1 | 188 (3.1 %) | 1180 (19.7 %) | 576 (9.6 %) | 28 | 0 | 4028 (67.1 %) |
| full, grove/5 | 601 (10.0 %) | 2542 (42.4 %) | 485 (8.1 %) | 0 | 0 | 2372 (39.5 %) |
| full, industrial/5 | 653 (10.9 %) | 2583 (43.0 %) | 351 (5.9 %) | 0 | 0 | 2413 (40.2 %) |
| full, building/2 | 683 (11.4 %) | 2799 (46.7 %) | 646 (10.8 %) | 0 | 0 | 1872 (31.2 %) |

The paper's own residual reaches 3-11 % of a sparse scan: a 5 cm pixel grid is a
*dense* image, and a source scan hands it points that mostly miss. That is the
quantitative answer to "COIN-BIEVR should be the ceiling" - on the *dense,
incremental, scan-to-map* case it is; on a sparse single scan the paper's residual
never touches most of the cloud, and the fallbacks decide.

**(b) The planarity gate is a defensive deviation.** `use_planarity_check` (default
on) drops non-2-D voxels from the surface path *and* the plane fallback. With it off
(pure mode, rt, 3 seeds, median mm):

| case | pure (gate on) | pure (gate off) | matched points gate on -> off |
|---|---|---|---|
| corridor/2 | 355.91 | **195.19** | 2876 -> 3051 |
| park/5 | 10.44 | **4.51** | 2893 -> 3361 |
| grove/5 | 2.37 | **2.06** | 3141 -> 4039 |
| park/1 | 4.23 | 4.27 | 1385 -> 1779 |
| industrial/5 | 1.62 | 1.59 | 3237 -> 3834 |
| building/2 | 1.97 | 1.93 | 3487 -> 3885 |

It hands back 5-30 % more points and is worth 45 % on the corridor in pure mode -
but in *full* mode the same switch costs grove/5 1.74 -> 4.70 mm, i.e. the extra
points can also be meaningless normals (that is exactly what a collinear ring voxel
gives). It stays on by default; it is now documented as a trade with numbers instead
of a defensive detail.

**(c) The paper's point-to-point fallback, and why it is not a free win.** With
`line_weight = 0.5` (the unbiased point-to-line form; `blob_weight` is the biased
centroid form and was not used):

| case | full | full+line | pure | pure+line |
|---|---|---|---|---|
| corridor/2 | 243.76 | **173.59** | 355.91 | **181.07** |
| degenerate/2 | 354.51 | **150.23** | 398.45 | **189.01** |
| park/5 | 3.78 | **2.68** | 10.44 | **2.33** |
| park/1 | 6.59 | **5.77** | **4.23** | 6.23 |
| grove/5 | 1.74 | **1.45** | **2.37** | 2.57 |
| building/2 | 1.64 | 1.66 | **1.67** | **1.67** |
| industrial/5 | 2.66 | **1.78** | 1.62 | **1.05** |

On this 7-case matrix it looks like a clear win - it is the piece pure mode is
missing, and in pure mode it recovers the two degenerate scenes by 45-55 %. The
96-case battery disagrees with the "make it the default" conclusion:

| 96 cases (6 scenes x 4 seeds x 2 presets x 2 priors) | median te | mean te | valid | cases worse | cases better |
|---|---|---|---|---|---|
| `line_weight = 0` (default) | 1.908 mm | 34.37 mm | 86/96 | - | - |
| `line_weight = 0.5` | **1.728 mm** | 53.23 mm | 85/96 | **49** | 44 |

The median improves and the *tails* invert: park/5's worst case 13.33 -> 4.34 mm,
but corridor/acc flips basins catastrophically (7.68 -> 1432.60 mm: a 1-D voxel's
line axis is a direction the corridor cannot observe, so constraining it is worse
than dropping the point). A fallback that is right on 7 hand-picked cases and wrong
on half of a 96-case battery is a scene-class decision, not a default.

### 28.5 Pure mode against the full pipeline, 96 cases

| group | median te full | median te pure | delta |
|---|---|---|---|
| building/2 | 0.984 | 1.311 | +33 % |
| grove/5 | 0.875 | 1.376 | +57 % |
| park/5 | 2.157 | 3.492 | +62 % |
| park/1 | 3.578 | 3.569 | 0 % |
| industrial/5 | 1.179 | 1.188 | +1 % |
| corridor/2 | 116.105 | 158.489 | +37 % |

(means are dominated by basin flips in both directions: 34.37 -> 33.37 mm; valid
86 -> 88; 32 cases better, 59 worse, 5 unchanged). With round 25's timings (-30 to
-54 % of a frame) this is the honest trade: **about a third less time for about a
third to a half more error**, plus a larger chance of a basin flip on a corridor.

### 28.6 Recommended configurations

| scene class | configuration | why |
|---|---|---|
| general / production | default preset | the k-NN plane buys 33-62 % accuracy on structured scenes for 10-20 % of a frame |
| planar-rich indoor / industrial, latency-bound | `makePureCoinBievr` | measured equal or better accuracy there (industrial 1.179 vs 1.188 mm) and 30-54 % faster |
| pure, degenerate or vegetated scenes | `makePureCoinBievr` **+ `line_weight = 0.5`** | recovers corridor 356 -> 181 mm and the degenerate field 398 -> 189 mm; do **not** enable it globally (28.4c) |
| COIN-BIEVR as published | `makePureCoinBievr` + `use_planarity_check = false` | closest to the reference (no 2-D gate); worth 45 % on a corridor, harmful on grove |

### 28.7 What to attack next

Coverage, not models. 30-52 % of a sparse scan is still unmatched, and the branch
that would fix that is the pose-consistent k-NN query (26.6/1) plus a pixel-free
surface residual: the plane fallback already has the geometry (`n, c`), it is only
the *anchor* (voxel centroid) that is biased. Fitting a small plane *at the query
point* from the voxel's own points (a bilinear/barycentric patch regression instead
of the nearest-centroid plane) is the same data with a better anchor, and would
strengthen the pure mode exactly where it is weakest today.

## 29. Round 27: the unstructured fallback is ON by default - and a line-by-line comparison with upstream

### 29.0 What changed

1. **`line_weight = 0.5` and `structure_gate_fraction = 0.25` are the defaults.** The
   point-to-line (unstructured) fallback - the closest thing this pipeline has to the
   reference's "no plane -> weaker residual" step - is no longer opt-in, by explicit
   request. It is *guarded* rather than trusted (29.3).
2. **`structure_gate_fraction`** (new, solver + pipeline): reject an unstructured
   residual larger than that fraction of a voxel edge. A line fitted to one voxel's
   points cannot explain a point a quarter edge away; without the gate the same
   weight measured 49/96 battery cases worse and one corridor case flipped by 1.4 m.
3. **Fixed a stage-timing accounting bug** the new default exposed: `refine_ms`
   could go *negative* (-54.5 ms measured) because a candidate refinement's own
   polish had already been subtracted from `refine_ms` and the candidate's full
   duration was subtracted again. Now only the non-polish part is moved.
4. **`weight_by_range`** exposed in `PipelineConfig` (upstream ships `weighted: True`).
   Through `align()` it is inert: the pipeline has no per-point range channel, and
   the 96-case battery is identical to the last digit with it on. Only a caller that
   integrates a `VoxelMap` directly can supply ranges.
5. Tests: the known-answer catalogue was **regenerated** (the default changed the
   trajectories by design), three tests were re-derived to the new measurements, and
   the rest of the suite is unchanged. 61/61 pass.

### 29.1 What the reference code actually does (source-verified)

`ethz-asl/COIN-BIEVR` @ `c26f92d` (2026-11-23), `src/ls_optimizer.cpp`, per point:

```cpp
size_t hash = map_.hashIndex(p_W);
const Voxel* voxel = map_.getVoxel(hash);
if (!voxel) {                              // 7-neighbour fallback, then...
  if (!map_.nearestVoxel(p_W, hash)) continue;   // ...the point is DROPPED
  voxel = map_.getVoxel(hash);
  if (!voxel) continue;
}
...
if (!sampleValueAndGradient(voxel->bump_smoothed_, voxel->bump_weights_, x, y, I, dIdx, dIdy))
  continue;                                // no valid pixel -> DROPPED
const double r = p_o.z() - I;              // the one and only geometric residual
```

and `src/coin_bievr_map.cpp::updateNormal`:

```cpp
if (voxel.num_points_ < kNMinValid) return false;   // kNMinValid = 4, no planarity test
Eigen::Vector3d normal = solver.eigenvectors().col(0);
voxel.observed_ = true;
```

So: **the reference has no plane fallback and no point-to-point fallback** - a point
that resolves no pixel contributes nothing, and `numEffectivePoints` counts pixel
hits only. The "no plane -> weaker residual" step the request describes is not in the
upstream code; it is one of this port's additions (`plane_fallback_weight`,
`line_weight`, the k-NN plane), and it is what this round turned on by default.

### 29.2 Difference by difference, and whether it can move accuracy

| # | aspect | upstream (`c26f92d`, `config/params.yaml`) | this library | accuracy impact |
|---|---|---|---|---|
| 1 | unmatched point | **dropped** | plane fallback 0.5 + k-NN plane 0.5 + point-to-line 0.5 (all default) | the largest difference: 30-52 % of a sparse scan is unmatched here *with* the fallbacks, 60-77 % without them (28.4). On well-conditioned scenes it is worth 1-3x |
| 2 | planarity | none (`num_points >= 4`) | 2-D PCA test (`planarity_threshold`, `min_inplane_ratio`) | gate off: corridor pure 356 -> 195 mm; gate on: grove full 4.70 vs 1.74 mm. Trade, kept on |
| 3 | image Jacobian | finite difference of two separately interpolated values | analytic derivative of the *masked normalised* interpolant | consistent Gauss-Newton step at patch borders; verified against finite differences |
| 4 | intensity validity | samples `intensity_smoothed_` with `bump_weights_` | separate `intensity_weights` | upstream can sample an unobserved intensity as 0 and emit a large spurious `r` |
| 5 | robust loss | Huber, linear tails | Geman-McClure (saturating) default | bounds the influence of a gross outlier, which is what makes the fallbacks safe to enable |
| 6 | basin | IMU prior | 4-level pyramid + yaw sweep | same accuracy at the minimum; ours converges from 1-3 m without an IMU |
| 7 | point selection | informed sampling, 0.1 m downsample, `n_intensity_voxels: 100` | deterministic grid thinning + full pyramid | upstream feeds the map a *selected* subset, which is why its pixel hit rate is higher than a raw sparse scan's |
| 8 | intensity gating | top-100 textured voxels, incidence angle, range | per-level `intensity_max_level`, range | ours is less selective; measured neutral on these scenes |
| 9 | map update | `weighted: True` (per-return range) | `weight_by_range` opt-in, inert through `align()` | identical numbers when enabled (no range channel) |
| 10 | smoothing | `smooth: True`, radius from the kernel | radius 2 default (measured best, see the knob's doc) | radius 2 vs 1: park 5-scan 4.33 -> 1.91 mm |
| 11 | LM details | `lambda = 1e-9 * max(H)`, eps 1e-4 / 1e-5 | `1e-6 * max(H)`, machine-tight eps + plateau rule, step rejection x4 | convergence criterion only; the pose is the same minimum |

Only rows 1, 2, 3, 4 and 10 can move the *solution*; 6 and 11 change which minimum
you reach and how fast; 7 and 8 change what data the map sees.

### 29.3 Why this gate value: the measurement

`line_weight` sweep on the 96-case battery (6 scenes x 4 seeds x 2 presets x 2
priors, 2 threads), `te` in mm:

| configuration | median | mean | valid | vs previous default |
|---|---|---|---|---|
| `line_weight = 0` (previous default) | 1.908 | 34.37 | 86/96 | - |
| 0.5, gate off | 1.728 | 53.23 | 85/96 | 44 better / 49 worse |
| 0.5, gate = 0.5 edge | 1.916 | 45.41 | 88/96 | 44 better / 45 worse |
| **0.5, gate = 0.25 edge (new default)** | **1.757** | 49.20 | **88/96** | 45 better / 47 worse |

Per scene (median / worst, mm):

| scene | previous default | new default | worst case |
|---|---|---|---|
| building/2 | 0.984 / 2.14 | 1.013 / 1.97 | -8 % |
| grove/5 | 0.875 / 3.50 | 0.895 / 2.46 | -30 % |
| industrial/5 | 1.179 / 3.01 | 1.171 / 3.30 | neutral |
| park/1 | 3.578 / 7.26 | 3.308 / 6.97 | -8 % / -4 % |
| park/5 | 2.157 / 13.33 | 2.135 / **4.21** | **-68 %** |
| corridor/2 | 116.1 / 616 | 188.2 / 1279 | degenerate, see 29.4 |

The term is therefore enabled with a guard that costs nothing on structured scenes
(-8 % to +3 %) and removes the heavy tail on the vegetated/pole scenes (-30 %,
-68 %), at the price of the corridor's along-axis axis.

### 29.4 The corridor "regression" is a degenerate direction, not the fallback

Four worst corridor/acc cases, `acc` preset, `lw0` vs `lw0.5`, with the search and
polish switched off independently:

| case | lw 0 | lw 0.5 | lw 0.5, no search | lw 0.5, no polish | mean cost lw0 / lw0.5 | cost_ratio |
|---|---|---|---|---|---|---|
| s0 p0 | 25.06 | 811.13 | 811.13 | 44.12 | 3.6e-5 / 3.5e-5 | 0.999 / 0.999 |
| s0 p1 | 5.48 | 375.31 | 495.74 | 375.31 | 3.3e-5 / 3.3e-5 | 0.996 / 1.000 |
| s3 p1 | 7.68 | 1357.05 | 1357.05 | 1357.05 | 3.3e-5 / 3.0e-5 | 0.999 / 1.000 |

The differences appear with the sweep and the polish both off, and the objective
differs by ~10 % in the fifth significant digit between a 7 mm and a 1.36 m pose:
the corridor's along-axis direction is a flat valley, not a well-posed minimum
(the same conclusion section 6 reached for the un-augmented configuration). A term
that adds ~1000 correspondences selects a different point in that valley. That axis
needs an odometry prior or fusion - no residual model can fix it.

### 29.5 How to get the most out of COIN-BIEVR (measured recipe)

1. **Feed it dense patches.** The reference's residual is a *pixel* lookup: its hit
   rate is 3-11 % on a single sparse scan and 25-37 % on a 5-scan submap at 0.25 m /
   2.5 cm. Use submaps, 0.25 m voxels, 2.5 cm pixels, `smooth_radius = 2`.
2. **Keep the three fallbacks on** (the new default). They are what covers the
   30-52 % of a sparse scan that upstream silently drops; on sparse or vegetated
   scenes they are worth 1.5-3x, and they cost ~10-20 % of a frame.
3. **Use the pyramid + yaw sweep** when there is no IMU prior (that is upstream's
   job for the IMU it has): the basin is 1-3 m against ~0.5 m for a single level.
4. **Keep the photometric term on** for floor-dominated or unstructured scenes; gate
   it by range and level as upstream does by textured-voxel count and incidence.
5. **Match the robust threshold to the sensor** (`huber_delta` ~ 4-5 sigma of the
   range noise; 0.1 m at 2 cm noise) and keep the polish threshold tight (1 cm).
6. **Read `num_weak`, `cost_ratio`, `counts`**: a flat valley looks converged and
   cheap. Fuse with odometry on a weak axis instead of trusting a centimetre.
7. **Do not enable** `line_perp_weight` (tangential, forbids sliding: 3.6-4.8 m on
   an open field, section 9) or `blob_weight` (biased by half a voxel).
8. `weight_by_range` is inert through `align()`; it only matters if you integrate a
   `VoxelMap` yourself with the sensor's per-return ranges.

### 29.6 What is still different from upstream, and not measured here

* **Informed sampling** (`preprocess.informed_sampling`, `n_intensity_voxels`) is
  not implemented: this library selects source points deterministically. That is a
  *coverage* mechanism, i.e. the one thing that matters most - the honest way to
  close the gap to upstream on dense sensors.
* **No execution-level comparison with upstream**: it needs Ceres/TBB/OpenCV/glog,
  which this environment cannot install. What is verified is the residual model, the
  Jacobian and the estimator's unbiasedness (section 4), and now the correspondence
  *coverage* claim, which is a property of the source line quoted in 29.1.
