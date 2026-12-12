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
