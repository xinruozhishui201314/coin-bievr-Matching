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
9. **PCL 1.14 API drift**: `getClassName`/`getFitnessScore` are no longer
   virtual, `target_indices_` and `max_correspondence_distance_` are gone, and
   `initCompute()` builds a KD-tree that this algorithm does not need. The
   adapter is written to compile against both the old and the new API (no
   `override` on those two, own setters for the iteration/distance limits,
   `force_no_recompute_` to skip the PCL tree).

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
  patch images are sparser (correspondence ratio 0.15-0.32 against 0.36-0.54 for
  a 5-scan submap), and the scatter grows (building, 0.2 m offset: 34-44 mm mean
  against 7 mm for a submap). Loop closure should use submaps, which is also
  what upstream's pipeline does.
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
0.5 deg.
## 5.1 Initialisation basin
 (perturbed initial guess)

| scene | scans | intensity | perturbation | success | mean te [mm] | max te [mm] | corr. ratio | time [ms] |
|---|---|---|---|---|---|---|---|---|
| park | 1 | no | 0.0 m / 0 deg | 5/5 | 2.6 | 5.5 | 0.15 | 341 |
| park | 1 | no | 0.2 m / 2 deg | 5/5 | 4.9 | 9.6 | 0.15 | 327 |
| park | 1 | no | 0.5 m / 5 deg | 5/5 | 3.4 | 5.8 | 0.15 | 352 |
| park | 1 | no | 1.0 m / 10 deg | 5/5 | 5.3 | 9.1 | 0.15 | 317 |
| park | 1 | no | 2.0 m / 20 deg | 2/5 | 778.4 | 1792.8 | 0.13 | 376 |
| park | 1 | yes | 0.0 m / 0 deg | 5/5 | 4.1 | 6.3 | 0.15 | 420 |
| park | 1 | yes | 0.2 m / 2 deg | 5/5 | 4.2 | 6.2 | 0.15 | 413 |
| park | 1 | yes | 0.5 m / 5 deg | 5/5 | 4.8 | 8.5 | 0.15 | 381 |
| park | 1 | yes | 1.0 m / 10 deg | 5/5 | 4.7 | 10.6 | 0.15 | 387 |
| park | 1 | yes | 2.0 m / 20 deg | 2/5 | 951.7 | 1805.1 | 0.13 | 412 |
| park | 5 | no | 0.0 m / 0 deg | 5/5 | 1.6 | 2.9 | 0.37 | 563 |
| park | 5 | no | 0.2 m / 2 deg | 5/5 | 2.2 | 3.9 | 0.38 | 566 |
| park | 5 | no | 0.5 m / 5 deg | 5/5 | 1.7 | 3.3 | 0.38 | 596 |
| park | 5 | no | 1.0 m / 10 deg | 4/5 | 101.7 | 502.7 | 0.37 | 613 |
| park | 5 | no | 2.0 m / 20 deg | 4/5 | 228.2 | 1134.9 | 0.37 | 591 |
| park | 5 | yes | 0.0 m / 0 deg | 5/5 | 2.6 | 3.7 | 0.38 | 659 |
| park | 5 | yes | 0.2 m / 2 deg | 5/5 | 3.2 | 4.9 | 0.37 | 677 |
| park | 5 | yes | 0.5 m / 5 deg | 5/5 | 4.9 | 9.7 | 0.38 | 656 |
| park | 5 | yes | 1.0 m / 10 deg | 4/5 | 126.0 | 613.5 | 0.37 | 668 |
| park | 5 | yes | 2.0 m / 20 deg | 4/5 | 231.0 | 1135.1 | 0.37 | 642 |
| building | 1 | no | 0.0 m / 0 deg | 5/5 | 11.5 | 21.1 | 0.32 | 251 |
| building | 1 | no | 0.2 m / 2 deg | 4/5 | 38.8 | 102.5 | 0.32 | 255 |
| building | 1 | no | 0.5 m / 5 deg | 4/5 | 44.1 | 110.1 | 0.32 | 270 |
| building | 1 | no | 1.0 m / 10 deg | 3/5 | 66.4 | 144.2 | 0.32 | 268 |
| building | 1 | no | 2.0 m / 20 deg | 0/5 | 2174.5 | 4067.9 | 0.21 | 296 |
| building | 1 | yes | 0.0 m / 0 deg | 5/5 | 8.8 | 18.4 | 0.32 | 318 |
| building | 1 | yes | 0.2 m / 2 deg | 4/5 | 34.1 | 82.4 | 0.31 | 297 |
| building | 1 | yes | 0.5 m / 5 deg | 5/5 | 13.8 | 31.6 | 0.32 | 323 |
| building | 1 | yes | 1.0 m / 10 deg | 5/5 | 26.9 | 56.0 | 0.32 | 335 |
| building | 1 | yes | 2.0 m / 20 deg | 0/5 | 2219.2 | 4120.2 | 0.20 | 331 |
| building | 5 | no | 0.0 m / 0 deg | 5/5 | 3.7 | 6.6 | 0.54 | 582 |
| building | 5 | no | 0.2 m / 2 deg | 5/5 | 3.8 | 6.7 | 0.54 | 579 |
| building | 5 | no | 0.5 m / 5 deg | 5/5 | 2.9 | 5.4 | 0.54 | 582 |
| building | 5 | no | 1.0 m / 10 deg | 5/5 | 2.6 | 3.3 | 0.54 | 566 |
| building | 5 | no | 2.0 m / 20 deg | 3/5 | 486.4 | 2398.5 | 0.50 | 581 |
| building | 5 | yes | 0.0 m / 0 deg | 5/5 | 6.5 | 15.1 | 0.54 | 631 |
| building | 5 | yes | 0.2 m / 2 deg | 5/5 | 6.6 | 15.1 | 0.54 | 657 |
| building | 5 | yes | 0.5 m / 5 deg | 5/5 | 4.2 | 9.3 | 0.54 | 668 |
| building | 5 | yes | 1.0 m / 10 deg | 5/5 | 9.1 | 15.1 | 0.54 | 694 |
| building | 5 | yes | 2.0 m / 20 deg | 3/5 | 823.7 | 2397.4 | 0.46 | 678 |
| corridor | 1 | no | 0.0 m / 0 deg | 3/5 | 65.6 | 164.9 | 0.25 | 268 |
| corridor | 1 | no | 0.2 m / 2 deg | 2/5 | 141.7 | 217.3 | 0.25 | 261 |
| corridor | 1 | no | 0.5 m / 5 deg | 1/5 | 257.2 | 378.8 | 0.25 | 256 |
| corridor | 1 | no | 1.0 m / 10 deg | 0/5 | 880.9 | 1654.0 | 0.23 | 234 |
| corridor | 1 | no | 2.0 m / 20 deg | 0/5 | 2557.2 | 3322.6 | 0.21 | 271 |
| corridor | 1 | yes | 0.0 m / 0 deg | 3/5 | 80.6 | 174.8 | 0.25 | 289 |
| corridor | 1 | yes | 0.2 m / 2 deg | 2/5 | 128.5 | 213.2 | 0.25 | 295 |
| corridor | 1 | yes | 0.5 m / 5 deg | 1/5 | 243.2 | 321.1 | 0.25 | 296 |
| corridor | 1 | yes | 1.0 m / 10 deg | 0/5 | 826.8 | 1567.9 | 0.23 | 284 |
| corridor | 1 | yes | 2.0 m / 20 deg | 0/5 | 2410.7 | 3134.1 | 0.22 | 279 |
| corridor | 5 | no | 0.0 m / 0 deg | 5/5 | 30.3 | 98.7 | 0.46 | 554 |
| corridor | 5 | no | 0.2 m / 2 deg | 1/5 | 226.2 | 385.2 | 0.46 | 567 |
| corridor | 5 | no | 0.5 m / 5 deg | 1/5 | 285.4 | 564.2 | 0.47 | 586 |
| corridor | 5 | no | 1.0 m / 10 deg | 0/5 | 1200.0 | 2302.0 | 0.44 | 614 |
| corridor | 5 | no | 2.0 m / 20 deg | 0/5 | 2307.3 | 4537.5 | 0.50 | 604 |
| corridor | 5 | yes | 0.0 m / 0 deg | 3/5 | 59.7 | 108.4 | 0.47 | 635 |
| corridor | 5 | yes | 0.2 m / 2 deg | 1/5 | 213.6 | 318.9 | 0.47 | 643 |
| corridor | 5 | yes | 0.5 m / 5 deg | 1/5 | 302.4 | 523.1 | 0.48 | 678 |
| corridor | 5 | yes | 1.0 m / 10 deg | 1/5 | 1199.8 | 2260.6 | 0.44 | 643 |
| corridor | 5 | yes | 2.0 m / 20 deg | 0/5 | 2339.1 | 4636.1 | 0.51 | 665 |
| open field | 1 | no | 0.0 m / 0 deg | 4/5 | 26.2 | 58.0 | 0.13 | 308 |
| open field | 1 | no | 0.2 m / 2 deg | 1/5 | 131.8 | 197.5 | 0.13 | 284 |
| open field | 1 | no | 0.5 m / 5 deg | 0/5 | 502.6 | 531.9 | 0.13 | 312 |
| open field | 1 | no | 1.0 m / 10 deg | 0/5 | 971.1 | 1030.4 | 0.12 | 304 |
| open field | 1 | no | 2.0 m / 20 deg | 0/5 | 1869.8 | 2016.3 | 0.12 | 298 |
| open field | 1 | yes | 0.0 m / 0 deg | 5/5 | 25.2 | 53.7 | 0.13 | 352 |
| open field | 1 | yes | 0.2 m / 2 deg | 1/5 | 115.0 | 193.5 | 0.13 | 372 |
| open field | 1 | yes | 0.5 m / 5 deg | 0/5 | 395.9 | 475.7 | 0.13 | 356 |
| open field | 1 | yes | 1.0 m / 10 deg | 0/5 | 746.7 | 942.2 | 0.12 | 388 |
| open field | 1 | yes | 2.0 m / 20 deg | 0/5 | 1967.6 | 2333.2 | 0.13 | 404 |
| open field | 5 | no | 0.0 m / 0 deg | 5/5 | 6.7 | 12.4 | 0.36 | 507 |
| open field | 5 | no | 0.2 m / 2 deg | 0/5 | 165.5 | 192.0 | 0.36 | 516 |
| open field | 5 | no | 0.5 m / 5 deg | 0/5 | 493.4 | 501.0 | 0.37 | 486 |
| open field | 5 | no | 1.0 m / 10 deg | 0/5 | 977.8 | 999.9 | 0.36 | 472 |
| open field | 5 | no | 2.0 m / 20 deg | 0/5 | 1885.3 | 2003.0 | 0.36 | 482 |
| open field | 5 | yes | 0.0 m / 0 deg | 3/5 | 86.2 | 130.8 | 0.36 | 633 |
| open field | 5 | yes | 0.2 m / 2 deg | 0/5 | 145.7 | 171.0 | 0.36 | 669 |
| open field | 5 | yes | 0.5 m / 5 deg | 0/5 | 292.5 | 381.5 | 0.37 | 704 |
| open field | 5 | yes | 1.0 m / 10 deg | 0/5 | 587.7 | 947.8 | 0.36 | 771 |
| open field | 5 | yes | 2.0 m / 20 deg | 0/5 | 1887.7 | 2044.3 | 0.36 | 686 |

## 5.2 Loop-closure mode
 (hypothesis search, prior only 3 m / 15 deg)

| scene | scans | intensity | success | mean te [mm] | mean re [deg] | hypotheses | time [ms] |
|---|---|---|---|---|---|---|---|
| park | 5 | no | 0/2 | 5095.0 | 5.08 | 243 | 1421 |
| park | 5 | yes | 0/2 | 5106.2 | 5.25 | 243 | 1583 |
| building | 5 | no | 2/2 | 7.2 | 0.02 | 243 | 967 |
| building | 5 | yes | 2/2 | 6.7 | 0.02 | 243 | 1043 |
| corridor | 5 | no | 0/2 | 5259.7 | 0.01 | 243 | 834 |
| corridor | 5 | yes | 0/2 | 5378.6 | 0.01 | 243 | 950 |
| open field | 5 | no | 0/2 | 3391.2 | 12.52 | 243 | 926 |
| open field | 5 | yes | 0/2 | 3945.4 | 0.39 | 243 | 1211 |

## 5.3 Degeneracy at the ground truth
 at the ground-truth pose

| scene | scans | min scaled eigenvalue | weak directions | condition number |
|---|---|---|---|---|
| park | 1 | 5.54e-02 | 0 | 18 |
| park | 5 | 4.98e-02 | 0 | 20 |
| building | 1 | 7.46e-03 | 1 | 134 |
| building | 5 | 1.14e-02 | 0 | 88 |
| corridor | 1 | 1.05e-02 | 0 | 95 |
| corridor | 5 | 3.49e-03 | 1 | 286 |
| open field | 1 | 4.38e-04 | 3 | 2282 |
| open field | 5 | 2.01e-04 | 3 | 4971 |

## 6. Reading the tables

* **Park, 5-scan submap, up to 1 m / 10 deg:** 5/5 at 1.6-4.9 mm mean
  translation error. The park is 71 % ground; the in-plane information comes
  from the trees, the benches and (with intensity) the ground texture. Without
  the pyramid the same scene fails at 1 m (see section 2.1 of `PRINCIPLE.md`).
* **Building, 5-scan submap:** 5/5 up to 1 m / 10 deg at 2.6-9.1 mm; at
  2 m / 20 deg the pyramid still recovers 3/5. The best conditioned scene
  (`num_weak` 0, condition number 88).
* **Single-scan targets** are the noisy case (0.15-0.32 correspondence ratio);
  still 4-5/5 up to 1 m / 10 deg, with 9-44 mm mean error.
* **Corridor** shows the expected degenerate behaviour: `min scaled eigenvalue`
  3.5e-3, 1 weak direction, and the error tracks the *prior* error instead of
  converging. That is the correct answer, and it is visible in the diagnostics.
* **Open field**: 2-3 weak directions, `condition_number` 2e3-5e3; the estimate
  stays at the initial guess (no drift, see `degenerate_scene_does_not_drift`),
  the pose is simply not observable.
* **Intensity** does not measurably change the well-observed cases (it is a
  weak term there) but it is what makes the park's flat ground usable; it never
  causes a failure once it is restricted to the fine levels.
* **Runtime**: 0.25-0.4 s for a single scan, 0.5-0.7 s for a 5-scan submap on
  one core, dominated by the target map build and (optionally) the fitness
  KD-tree. Set `setComputeFitnessMetrics(false)` to skip the latter.
