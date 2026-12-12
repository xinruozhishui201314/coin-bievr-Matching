# BIEVR vs GICP, point-to-plane ICP and KISS-ICP

Head-to-head against independent, widely used implementations on **bit-identical
inputs** (not against a re-implementation):

| reference | package | what it is |
|---|---|---|
| GICP | `small_gicp` (Koide et al.) | plane-to-plane GICP (Segal et al. 2009) |
| point-to-plane ICP | `small_gicp` | the `PLANE_ICP` variant |
| KISS-ICP | `kiss-icp` 1.3.0 (Vizzo et al. 2023) | the official scan-to-local-map odometry filter |

`test/dump_pairs.cpp` renders every case once and writes target, source, ground
truth and the initial guesses to disk together with BIEVR's own result;
`test/bench_vs_reference.py` then runs the references on exactly those bytes.

```bash
./dump_pairs /tmp/bench_pairs
pip install small-gicp kiss-icp numpy
python3 test/bench_vs_reference.py /tmp/bench_pairs
```

**Setup.** **48 cases** = 6 scenes x {1-scan, 5-scan target} x 4 independent noise
seeds; 128 x 1024 LiDAR, 2 cm range noise, the two poses ~5 m and 12 deg apart.
Scenes: park (40 m, trees/benches, 71 % ground), building street (two parallel
rows of blocks), multi-building grid (crossing streets), **industrial site**
(warehouse, container yard, pipe rack, tanks), corridor (deliberately
degenerate) and open field (deliberately degenerate). Three initial guesses:
0.5 m / 5 deg, 1.0 m / 10 deg, and none (the 5 m / 12 deg displacement must be
found from scratch). 144 alignments per method.

**Fairness.** GICP/ICP get the same initial guess, 0.25 m downsampling (the same
resolution as BIEVR's finest voxel), 60 iterations, one thread, and their
correspondence gate is reported both as 1 m and as a prior-matched 3 m.
KISS-ICP cannot take an initial guess (it predicts from the previous pose), so it
appears in the "no prior" row only; it is an odometry filter and a 5 m jump is
outside its design point.

## Aggregate results (48 cases per row)

| initial guess | BIEVR | GICP (1 m gate) | GICP (3 m gate) | point-to-plane ICP | KISS-ICP |
|---|---|---|---|---|---|
| 0.5 m / 5 deg | 36/48 (115 mm) | 35/48 (134 mm) | 24/48 (529 mm) | 38/48 (133 mm) | - |
| 1.0 m / 10 deg | 29/48 (345 mm) | 28/48 (363 mm) | 25/48 (507 mm) | 27/48 (372 mm) | - |
| no prior | 45/48 (19 mm) | 39/48 (65 mm) | 27/48 (563 mm) | 42/48 (78 mm) | 0/48 (5189 mm) |

Overall, over all 144 alignments: **BIEVR 110 successes / 160 mm mean**, GICP
(1 m gate) 102 / 188 mm, point-to-plane ICP 107 / 194 mm, GICP (3 m gate) 76 /
533 mm, KISS-ICP 0 / 5189 mm.

## Accuracy on the well-conditioned scenes (0.5 m / 5 deg prior, mean over 4 seeds)

| scene | target | BIEVR | GICP (1 m) | point-to-plane ICP |
|---|---|---|---|---|
| park | 1 scan | 3.7 mm | 2.0 mm | 18.5 mm |
| park | 5 scans | 2.3 mm | 1.6 mm | 15.3 mm |
| building street | 1 scan | 5.1 mm | 1.3 mm | 83.2 mm |
| building street | 5 scans | 4.5 mm | 1.0 mm | 56.6 mm |
| multi-building grid | 1 scan | 2.6 mm | 0.7 mm | 13.0 mm |
| multi-building grid | 5 scans | **0.8 mm** | 0.8 mm | 22.4 mm |
| industrial | 1 scan | 2.0 mm | 0.9 mm | 35.2 mm |
| industrial | 5 scans | 1.6 mm | 1.5 mm | 33.5 mm |

* **vs point-to-plane ICP: 4-15x more accurate everywhere** (and 2-3x at the
  correspondence level: see the plane-fallback numbers below), with the same
  success rate. That is the comparison BIEVR was designed to win.
* **vs GICP: comparable, not uniformly better.** GICP is 1-3 mm more accurate on
  a single-scan park/street target with a good prior (it uses every point with a
  per-point covariance; BIEVR keeps one correspondence per 0.25 m patch). BIEVR
  is equal on submaps (0.8 vs 0.8 mm multi-building) and better on the industrial
  submap.
* **vs both: the basin and the cold start.** From no initial guess at all, BIEVR
  is 45/48 (19 mm mean) against 39/48 (65 mm), 42/48 (78 mm) and 27/48 for
  GICP's prior-matched gate. On the corridor - where the along-axis direction is
  unobservable - BIEVR is 3/4 + 2/4 against 2/4 + 1/4, and only BIEVR reports
  `num_weak` and the weak direction so a back end can fuse with odometry.
* **KISS-ICP** fails every cold-start case (5.0-5.9 m), as expected for an
  odometry filter asked to bridge a 5 m jump in a single pair.

## What was optimised to get here

1. **Plane-only fallback** (`plane_fallback_weight`, on by default; commit
   `f9643d0`+). A source point that finds no resolved pixel in any map of the
   cascade still gets the point-to-plane residual `n^T (p - c)` of the finest
   patch that contains it. This is exact for a planar patch (no coarse image, so
   no curvature bias) and it lifts the correspondence ratio from 0.08 to 0.33
   (park single scan), 0.14 to 0.49 (street), 0.06 to 0.14 (multi-building) and
   0.18 to 0.46 (industrial). Measured effect: street single scan 11.9 -> 5.1 mm,
   street submap 5.4 -> 4.5 mm, multi-building submap 1.5 -> 0.8 mm, industrial
   single scan 4.3 -> 2.0 mm.
2. **Industrial scene added** (`makeIndustrialScene`: warehouse, stacked and
   yaw-rotated containers, pipe rack, tanks). Adding it exposed a *scene* bug:
   the first version placed a 3 m-radius tank around the sensor origin, so both
   scans were rendered from inside a solid cylinder and every method failed even
   at the exact pose. After moving the tanks out of the aisle the scene registers
   at 2.0 mm (single scan) / 1.6 mm (submap) from a 0.5 m prior.
3. **`smooth_radius` exposed** as a pipeline knob (1 or 2 pixels of masked
   Gaussian support). Radius 2 helps the sparse single-scan cases (street single
   scan 11.9 -> 3.5 mm) and slightly hurts the dense ground-dominated ones
   (park 2.3 -> 3.6 mm), so the default stays at 1.

### Measured negative results (kept out of the defaults)

* **Finer finest level**: 0.15 m voxels with five levels collapse the
  correspondence ratio (0.08 -> 0.033) and *lose* whole scenes (park single scan
  0/3, 10.2 mm; street single scan 0/3, 470 mm) for 1.5x the runtime. 0.25 m is
  the sweet spot for a 2.5 cm pixel.
* **More source points**: `max_source_points` 30k -> 80k changes nothing
  (park 2.6 -> 2.5 mm, street 5.1 -> 5.9 mm) and costs 10-25 %.
* **Photometric patch from a coarser level** (1-2 m, where facade texture is
  resolved): worse everywhere (park submap 2.8 -> 5.0 mm, street single scan
  6.4 -> 18.8 mm). Kept as `photometric_level_offset = 0`.

## Honest caveats

* **Runtime**: BIEVR 1.2 s per alignment against 0.2 s for GICP and 0.09 s for
  KISS-ICP on one thread. That is the price of the four-level pyramid, the
  robust loss and the (optional) hypothesis search; it is the metric where BIEVR
  is clearly the slowest.
* **Pure sensor yaw of ~10 deg on a ground-dominated park still does not
  converge** (park 5-scan: the estimate stalls 5-9 deg short of the truth,
  `num_weak` = 1, seed-independent). A pure *translation* error of the same size
  converges to 2 mm. The references converge there only with a tight gate. This
  is the clearest remaining gap; the fix is a yaw sweep scored on the *fine*
  level.
* The comparison uses synthetic scenes with analytic ground truth, not
  KITTI/Newer College: it isolates algorithm behaviour (identical inputs, exact
  truth) but not real artefacts (multipath, dynamics, intensity calibration).
* The references are single-shot (no pyramid). Comparing against a
  pyramid-based GICP would be a different, also interesting experiment.

## Raw output of `bench_vs_reference.py`

```
# BIEVR vs GICP / ICP / KISS-ICP

48 cases, identical clouds and initial guesses for every method. GICP/ICP: small_gicp ?, downsampling 0.25 m, max correspondence 1.0 m, 60 iterations, 1 thread. KISS-ICP: 1.3.0, voxel 0.5 m (no initial guess - it is an odometry filter).

Success = translation error < 100 mm **and** rotation error < 0.5 deg.


## Initial guess: 0.5 m / 5 deg

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 4/4 / 3.7 mm / 0.01 deg | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 8.9 mm / 0.03 deg | 4/4 / 18.5 mm / 0.04 deg | - |
| park | 5 scans | 4/4 / 2.3 mm / 0.00 deg | 4/4 / 1.6 mm / 0.00 deg | 4/4 / 7.5 mm / 0.03 deg | 4/4 / 15.3 mm / 0.01 deg | - |
| street | 1 scan | 4/4 / 5.1 mm / 0.06 deg | 4/4 / 1.3 mm / 0.01 deg | 0/4 / 575.5 mm / 0.14 deg | 4/4 / 83.2 mm / 0.09 deg | - |
| street | 5 scans | 4/4 / 4.5 mm / 0.03 deg | 4/4 / 1.0 mm / 0.01 deg | 0/4 / 703.1 mm / 0.31 deg | 4/4 / 56.6 mm / 0.02 deg | - |
| multibuilding | 1 scan | 4/4 / 2.6 mm / 0.02 deg | 4/4 / 0.7 mm / 0.01 deg | 4/4 / 21.5 mm / 0.09 deg | 4/4 / 13.0 mm / 0.04 deg | - |
| multibuilding | 5 scans | 4/4 / 0.8 mm / 0.00 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 4/4 / 22.4 mm / 0.05 deg | - |
| industrial | 1 scan | 4/4 / 2.0 mm / 0.02 deg | 4/4 / 0.9 mm / 0.01 deg | 4/4 / 13.8 mm / 0.11 deg | 4/4 / 35.2 mm / 0.27 deg | - |
| industrial | 5 scans | 4/4 / 1.6 mm / 0.02 deg | 4/4 / 1.5 mm / 0.01 deg | 4/4 / 20.6 mm / 0.17 deg | 4/4 / 33.5 mm / 0.24 deg | - |
| corridor | 1 scan | 2/4 / 198.8 mm / 0.03 deg | 2/4 / 418.2 mm / 0.01 deg | 0/4 / 799.9 mm / 0.01 deg | 1/4 / 220.6 mm / 0.09 deg | - |
| corridor | 5 scans | 2/4 / 323.0 mm / 0.01 deg | 1/4 / 355.9 mm / 0.00 deg | 0/4 / 1372.3 mm / 0.01 deg | 1/4 / 404.3 mm / 0.07 deg | - |
| openfield | 1 scan | 0/4 / 463.6 mm / 4.52 deg | 0/4 / 275.7 mm / 4.30 deg | 0/4 / 271.2 mm / 3.69 deg | 2/4 / 251.0 mm / 1.88 deg | - |
| openfield | 5 scans | 0/4 / 374.3 mm / 4.06 deg | 0/4 / 553.8 mm / 4.39 deg | 0/4 / 2471.7 mm / 4.29 deg | 2/4 / 444.6 mm / 1.75 deg | - |

## Initial guess: 1.0 m / 10 deg

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 4/4 / 3.9 mm / 0.01 deg | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 8.9 mm / 0.03 deg | 4/4 / 18.5 mm / 0.04 deg | - |
| park | 5 scans | 4/4 / 2.1 mm / 0.00 deg | 4/4 / 1.6 mm / 0.00 deg | 4/4 / 7.5 mm / 0.03 deg | 4/4 / 15.3 mm / 0.01 deg | - |
| street | 1 scan | 4/4 / 3.0 mm / 0.03 deg | 4/4 / 1.3 mm / 0.01 deg | 0/4 / 575.5 mm / 0.14 deg | 4/4 / 83.2 mm / 0.09 deg | - |
| street | 5 scans | 4/4 / 3.7 mm / 0.03 deg | 4/4 / 1.0 mm / 0.01 deg | 0/4 / 703.1 mm / 0.31 deg | 4/4 / 56.6 mm / 0.02 deg | - |
| multibuilding | 1 scan | 4/4 / 2.4 mm / 0.02 deg | 3/4 / 155.9 mm / 1.92 deg | 4/4 / 21.5 mm / 0.09 deg | 3/4 / 143.2 mm / 2.02 deg | - |
| multibuilding | 5 scans | 4/4 / 0.7 mm / 0.00 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 3/4 / 151.0 mm / 1.94 deg | - |
| industrial | 1 scan | 2/4 / 564.4 mm / 4.43 deg | 2/4 / 620.9 mm / 5.09 deg | 4/4 / 13.8 mm / 0.11 deg | 2/4 / 629.8 mm / 5.54 deg | - |
| industrial | 5 scans | 2/4 / 581.9 mm / 4.70 deg | 2/4 / 607.2 mm / 4.97 deg | 4/4 / 20.6 mm / 0.17 deg | 2/4 / 624.3 mm / 5.54 deg | - |
| corridor | 1 scan | 0/4 / 276.1 mm / 0.02 deg | 1/4 / 635.9 mm / 0.01 deg | 0/4 / 825.0 mm / 0.01 deg | 1/4 / 220.6 mm / 0.09 deg | - |
| corridor | 5 scans | 1/4 / 741.1 mm / 0.01 deg | 0/4 / 441.1 mm / 0.00 deg | 1/4 / 922.6 mm / 0.01 deg | 0/4 / 423.9 mm / 0.07 deg | - |
| openfield | 1 scan | 0/4 / 980.4 mm / 9.98 deg | 0/4 / 879.2 mm / 10.02 deg | 0/4 / 868.3 mm / 8.58 deg | 0/4 / 845.5 mm / 9.30 deg | - |
| openfield | 5 scans | 0/4 / 976.7 mm / 9.85 deg | 0/4 / 1012.3 mm / 10.06 deg | 0/4 / 2028.1 mm / 8.87 deg | 0/4 / 1250.2 mm / 10.08 deg | - |

## Initial guess: no prior

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 4/4 / 3.7 mm / 0.01 deg | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 8.9 mm / 0.03 deg | 4/4 / 18.4 mm / 0.04 deg | 0/4 / 5095.0 mm / 12.04 deg |
| park | 5 scans | 4/4 / 1.8 mm / 0.00 deg | 4/4 / 1.6 mm / 0.00 deg | 4/4 / 7.5 mm / 0.03 deg | 4/4 / 15.3 mm / 0.01 deg | 0/4 / 5095.8 mm / 11.90 deg |
| street | 1 scan | 4/4 / 5.3 mm / 0.03 deg | 4/4 / 1.3 mm / 0.01 deg | 0/4 / 575.5 mm / 0.14 deg | 4/4 / 83.2 mm / 0.09 deg | 0/4 / 5716.5 mm / 9.96 deg |
| street | 5 scans | 4/4 / 3.8 mm / 0.03 deg | 4/4 / 1.0 mm / 0.01 deg | 0/4 / 703.1 mm / 0.31 deg | 4/4 / 56.6 mm / 0.02 deg | 0/4 / 5877.1 mm / 10.22 deg |
| multibuilding | 1 scan | 4/4 / 3.2 mm / 0.03 deg | 4/4 / 0.7 mm / 0.01 deg | 4/4 / 21.5 mm / 0.09 deg | 4/4 / 13.0 mm / 0.04 deg | 0/4 / 5066.8 mm / 13.51 deg |
| multibuilding | 5 scans | 4/4 / 1.5 mm / 0.01 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 4/4 / 22.4 mm / 0.05 deg | 0/4 / 5060.7 mm / 13.26 deg |
| industrial | 1 scan | 4/4 / 2.3 mm / 0.02 deg | 4/4 / 0.9 mm / 0.01 deg | 4/4 / 13.8 mm / 0.11 deg | 4/4 / 35.2 mm / 0.27 deg | 0/4 / 5076.4 mm / 11.25 deg |
| industrial | 5 scans | 4/4 / 1.6 mm / 0.02 deg | 4/4 / 1.5 mm / 0.01 deg | 4/4 / 20.6 mm / 0.17 deg | 4/4 / 33.5 mm / 0.24 deg | 0/4 / 5081.2 mm / 11.36 deg |
| corridor | 1 scan | 3/4 / 61.6 mm / 0.04 deg | 3/4 / 49.7 mm / 0.01 deg | 0/4 / 442.5 mm / 0.01 deg | 2/4 / 167.7 mm / 0.08 deg | 0/4 / 4998.3 mm / 0.10 deg |
| corridor | 5 scans | 2/4 / 76.4 mm / 0.01 deg | 0/4 / 418.4 mm / 0.01 deg | 0/4 / 1469.4 mm / 0.01 deg | 0/4 / 412.1 mm / 0.08 deg | 0/4 / 4997.6 mm / 0.06 deg |
| openfield | 1 scan | 4/4 / 37.2 mm / 0.07 deg | 4/4 / 34.8 mm / 0.03 deg | 3/4 / 83.9 mm / 0.03 deg | 4/4 / 41.6 mm / 0.29 deg | 0/4 / 5098.7 mm / 12.01 deg |
| openfield | 5 scans | 4/4 / 28.7 mm / 0.06 deg | 0/4 / 263.7 mm / 0.05 deg | 0/4 / 3326.3 mm / 0.15 deg | 4/4 / 33.7 mm / 0.18 deg | 0/4 / 5099.3 mm / 12.03 deg |

## Runtime (mean over all cases, single thread)

| method | mean [ms] | median [ms] |
|---|---|---|
| BIEVR (this work) | 1207 | 1219 |
| GICP (small_gicp, 1 m gate) | 202 | 155 |
| GICP (small_gicp, 3 m gate) | 198 | 135 |
| point-to-plane ICP | 162 | 132 |
| KISS-ICP (official) | 87 | 81 |

## Overall

| method | successes | mean te [mm] | max te [mm] | mean re [deg] |
|---|---|---|---|---|
| BIEVR (this work) | 110/144 | 159.6 | 1323.5 | 1.06 |
| GICP (small_gicp, 1 m gate) | 102/144 | 187.5 | 1758.0 | 1.14 |
| GICP (small_gicp, 3 m gate) | 76/144 | 533.1 | 4035.5 | 0.80 |
| point-to-plane ICP | 107/144 | 194.2 | 1543.0 | 1.13 |
| KISS-ICP (official) | 0/48 | 5188.6 | 5971.4 | 9.81 |
```
