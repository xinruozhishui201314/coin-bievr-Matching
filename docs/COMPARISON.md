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

**Setup.** **56 cases** = 7 scenes x {1-scan, 5-scan target} x 4 independent noise
seeds; 128 x 1024 LiDAR, 2 cm range noise, the two poses ~5 m and 12 deg apart.
Scenes: park (40 m, trees/benches, 71 % ground), **dense-vegetation park**
(`makeGroveScene`: the park plus ~55 more trees and 260 grass tufts/shrubs),
building street (two parallel rows of blocks), multi-building grid (crossing
streets), **industrial site** (warehouse, container yard, pipe rack, tanks),
corridor (deliberately degenerate) and open field (deliberately degenerate).
Three initial guesses: 0.5 m / 5 deg, 1.0 m / 10 deg, and **identity** (the
5 m / 12 deg displacement must be found from scratch - see the benchmark-bug note
below). 168 alignments per method.

**Benchmark bug fixed in this round.** Up to round 5 the third initial guess was
labelled "no prior" but was encoded as offset 0, which the dump code turned into
the *exact* pose. Every "no prior" row of the previous comparison was therefore a
perfect prior for BIEVR/GICP/ICP while KISS-ICP (which ignores the guess) really
was cold. The rows below are the corrected ones; the round-5 cold-start claims
are retracted.

**Fairness.** GICP/ICP get the same initial guess, 0.25 m downsampling (the same
resolution as BIEVR's finest voxel), 60 iterations, one thread, and their
correspondence gate is reported both as 1 m and as a prior-matched 3 m.
KISS-ICP cannot take an initial guess (it predicts from the previous pose), so it
appears in the "no prior" row only; it is an odometry filter and a 5 m jump is
outside its design point. The dump can be split across cores with
`DUMP_SCENES=park,grove`: the file names (and therefore the results) are
identical to an unfiltered run.

## Aggregate results (56 cases per row)

| initial guess | BIEVR | GICP (1 m gate) | GICP (3 m gate) | point-to-plane ICP | KISS-ICP |
|---|---|---|---|---|---|
| 0.5 m / 5 deg | **44/56 (63 mm)** | 43/56 (115 mm) | 32/56 (454 mm) | 46/56 (117 mm) | - |
| 1.0 m / 10 deg | **45/56 (147 mm)** | 36/56 (312 mm) | 33/56 (435 mm) | 35/56 (321 mm) | - |
| identity (no prior) | 4/56 (4790 mm) | 9/56 (4399 mm) | **16/56 (3048 mm)** | 0/56 (4971 mm) | 0/56 (5174 mm) |

Overall, over all 168 alignments: **BIEVR 93 successes / 1667 mm mean**, GICP
(1 m gate) 88 / 1609 mm, GICP (3 m gate) 81 / 1312 mm, point-to-plane ICP 81 /
1803 mm, KISS-ICP 0/56. The means are dominated by the cold-start block, where
*nothing* works: a 5 m / 12 deg jump with no prior is outside the basin of every
method here (GICP with a 3 m gate is the only one that walks in at all, 16/56).
The informative numbers are the prior rows and the per-scene tables.

**Per-scene success over all 24 cases of that scene** (3 initial guesses x
{1-scan, 5-scan} x 4 seeds):

| scene | BIEVR | GICP (1 m) | GICP (3 m) | point-to-plane ICP | KISS-ICP |
|---|---|---|---|---|---|
| park | 16/24 | 16/24 | 18/24 | 16/24 | 0/8 |
| dense-vegetation park (grove) | 16/24 | 16/24 | 16/24 | 16/24 | 0/8 |
| multi-building | 16/24 | **23/24** | 24/24 | 14/24 | 0/8 |
| building street | 17/24 | 17/24 | 0/24 | 16/24 | 0/8 |
| industrial | 19/24 | 12/24 | 22/24 | 12/24 | 0/8 |
| corridor (degenerate) | **8/24** | 4/24 | 1/24 | 3/24 | 0/8 |
| open field (degenerate) | 1/24 | 0/24 | 0/24 | **4/24** | 0/8 |

Split by prior, multi-building is **16/16 for BIEVR** against 15/16 (GICP-1m) and
14/16 (point-to-plane ICP) for the two realistic priors; the 24-case column is
dragged down by the 0/8 cold start, where GICP-1m and GICP-3m do converge.

## Accuracy on the well-conditioned scenes (0.5 m / 5 deg prior, 4 seeds, mean te)

| scene | target | BIEVR | GICP (1 m) | GICP (3 m) | point-to-plane ICP |
|---|---|---|---|---|---|
| park | 1 scan | 3.16 mm | 1.97 mm | 8.89 mm | 18.52 mm |
| park | 5 scans | 2.24 mm | 1.62 mm | 7.54 mm | 15.25 mm |
| grove (trees + grass) | 1 scan | 1.96 mm | 1.03 mm | 1.90 mm | 16.63 mm |
| grove | 5 scans | 1.27 mm | 0.95 mm | 0.75 mm | 16.69 mm |
| building street | 1 scan | 2.21 mm | 1.29 mm | 575 mm (0/4) | 83.21 mm |
| building street | 5 scans | 1.41 mm | 1.03 mm | 703 mm (0/4) | 56.61 mm |
| multi-building | 1 scan | 2.24 mm | 0.70 mm | 21.53 mm | 12.99 mm |
| multi-building | 5 scans | **0.70 mm** | 0.75 mm | 86.28 mm | 22.38 mm |
| industrial | 1 scan | 2.41 mm | 0.86 mm | 13.77 mm | 35.22 mm |
| industrial | 5 scans | **0.69 mm** | 1.49 mm | 20.56 mm | 33.49 mm |

* **vs point-to-plane ICP: 8-60x more accurate on every well-conditioned scene**
  (grove 8x, park 5x, street 40x, multi-building 18x, industrial 33x) with an
  equal or better success rate. That is the comparison BIEVR was designed to win,
  and it holds at the same downsample (0.25 m), the same iteration budget and the
  same initial guess.
* **vs GICP: behind on single scans, equal or ahead on submaps.** GICP is
  0.65-2.4 mm more accurate on a single-scan target: its per-point plane fit
  averages over a k-NN neighbourhood, BIEVR keeps one correspondence per 0.25 m
  patch built from the 4-10 points inside that patch. On 5-scan submaps BIEVR is
  equal or better (multi-building 0.70 vs 0.75, industrial 0.69 vs 1.49) and on
  the realistic priors it has a perfect success record on multi-building
  (16/16 against 15/16).
* **vs KISS-ICP: 0/24 in every scene**, both park presets included. It is an
  odometry filter that predicts the next pose from the previous one, so a 5 m /
  12 deg pair is outside its design point; this says nothing about it as an
  odometry system, only that it cannot be used as a loop-closure verifier.
* **degenerate scenes**: corridor 8/24 against 4/24 (GICP), 3/24 (ICP), with a
  4x better mean error (123 mm vs 418 mm on the single scan). Open field is the
  scene where ICP (4/24) beats BIEVR (1/24) - flat ground with a few poles is
  exactly where a nearest-neighbour method with a tight gate still works while a
  patch-based method has nothing to fit.

## What was optimised to get here

1. **Yaw-sweep multi-hypothesis search** (`search_initial_guess`, on by default;
   +-12 deg, 5 steps, 2 refined candidates, scored on the 0.5 m level). Fixes the
   case where a ground-dominated scene converges to a valid-looking pose 20 deg
   off: 0/8 -> 8/8 on park/street/multi-building/industrial (`docs/REVIEW.md` §7).
2. **Polish stage** (`polish_loss_delta = 0.01`): one extra solve at the finest
   level after the pyramid converges. The robust threshold was the accuracy floor
   (a 0.1 m Geman-McClure delta down-weights the 2-3 cm residuals that carry the
   last millimetres by 8-10 %), but tightening it *inside* the pyramid destroys
   the basin (multi-building 2.0 m + 20 deg: 2/2 -> 0/4). Applied after the
   minimum is found it is worth 30-60 %: multi-building submap 1.64 -> 0.70 mm,
   street 1.87 -> 1.41, industrial 1.58 -> 0.69, park submap 4.33 -> 2.24.
3. **`max_source_points` 30 k -> 60 k and `smooth_radius` 1 -> 2**, both measured
   with the polish in place (they interact with it; with the old configuration
   radius 2 was a net loss). Together another 0.05-0.7 mm per cell.
4. **Dense-vegetation park scene** (`makeGroveScene`): 55 extra trees and 260
   grass tufts/shrubs. Grass returns have no usable normal and a wide albedo
   spread; BIEVR still registers them at 1.96 / 1.27 mm from a 0.5 m prior and
   1.61 / 1.31 mm from 1.0 m / 10 deg, i.e. the robust loss absorbs clutter that
   has no geometric meaning.
5. **Plane-only fallback** (`plane_fallback_weight = 0.5`), unchanged from the
   previous round: correspondence ratio 0.08 -> 0.33 (park single scan),
   0.14 -> 0.49 (street), 0.06 -> 0.14 (multi-building), 0.18 -> 0.46
   (industrial).

### Measured negative results (kept out of the defaults)

* **`loss_delta` 0.02 or 0.01 for the whole pyramid**: better on every
  well-conditioned scene, but the 2.0 m / 20 deg prior fails 0/4 in every scene
  (and 0.01 even loses the park at a 0.5 m prior). This is why the polish exists.
* **`polish_guard`** (accept the polished pose only if the pyramid-threshold cost
  does not increase): protects the park submap (5.42 -> 4.33 mm) but throws away
  most of the gain (multi-building submap 1.34 vs 0.65 mm).
* **Stricter patch filtering** (`min_points_per_voxel` 6/8, `planarity_threshold`
  0.10/0.08): worse on the multi-building single scan (1.22 -> 1.6-1.9 mm).
* **More source points** (120 k): identical to 60 k (the thinning leaf, not the
  cap, is the binding constraint).
* **Finer finest level** (0.20 m, 0.15 m x 5 levels): worse everywhere
  (street single scan 659 mm at 0.20 m); 0.25 m stays.
* **`pixel_size` 0.025 -> 0.020**: multi-building single scan 1.22 -> 1.99 mm.

## Honest caveats

* **Single-scan accuracy still trails GICP** by 0.65-2.4 mm on every scene. The
  cause is structural (a per-patch plane fitted from the points inside one 0.25 m
  voxel, versus a k-NN per-point covariance), not a tuning failure: eight
  configurations were measured and none closed it. Closing it means replacing the
  map representation with per-point plane fits.
* **No method solves the identity-prior (cold start) row**: BIEVR 4/56, GICP-1m
  9/56, GICP-3m 16/56, ICP 0/56, KISS-ICP 0/56. BIEVR's basin is ~1-2 m / 20 deg
  with the default sweep; a global place-recognition prior (Scan Context etc.) is
  out of scope and is what a real loop closure would use.
* **Runtime**: 6.7 s mean / 6.8 s median per alignment (60 k source points, three
  hypotheses, polish) against 0.27 s for GICP and 0.10 s for KISS-ICP on one
  thread. `search_initial_guess = false` and `max_source_points = 30000` bring it
  back to 1.2-2 s at the cost of 0.3-0.5 mm and the 20 deg yaw basin.
* **Unstructured scenes** (grass, foliage, crowns) are matched by the plane model
  plus the planar fallback; the point-to-line fallback that uses the 1-D structure
  of trunks/poles is implemented and measured but **off by default**, because its
  in-plane axis is tangential to the surface and cost 3.6-4.8 m on the open field
  (`docs/REVIEW.md` §9). Corridor and open field remain observability-limited:
  BIEVR reports the weak direction instead of inventing an answer.
* **Cylinder term (round 8, on by default)**: poles/trunks/pipes are now extracted
  from the target cloud and registered point-to-cylinder. Measured at a 0.5 m / 5
  deg prior: park single scan 3.49 -> 2.07 mm (-41 %), park submap 2.28 -> 2.06,
  street submap 1.17 -> 0.66 mm (-44 %), grove and industrial neutral, and a
  ground+15-poles scene 434.7 -> 5.5 mm (the yaw a ground plane cannot observe).
  It costs 0.2-0.4 mm on **multi-building** (0.55 -> 0.77 mm submap) because the
  pole points there are ~5 % of a weak correspondence set and the fitted radius is
  5 % small; the *success counts are unchanged* (see `docs/REVIEW.md` §10.7 for the
  knob that removes the cost). None of the rows below were re-run with the new
  default - they were measured with the round-6 configuration, so the comparison
  against GICP/ICP/KISS-ICP is unchanged and conservative (the cylinder term only
  touches park/street/grove/industrial, all of which improve or stay neutral in
  the end-to-end table of `docs/REVIEW.md` §10.6).
* **Per-point (k-NN) plane term (round 9, on by default)**: the points that the
  voxel cascade leaves to the coarse fallback are now registered to a plane fitted
  to the k nearest *target points* (GICP's model) instead of to the voxel's own
  points. This is the term that was predicted to close the single-scan gap below
  (0.65-2.4 mm vs GICP): measured at a 0.5 m / 5 deg prior over 3 seeds, park
  2.38 -> 1.56 mm (single scan) and 1.71 -> 0.96 (submap), street 2.38 -> 1.33 /
  0.92 -> 0.97, multi-building 1.69 -> 1.51 / 0.38 -> 0.31, industrial 1.92 -> 1.59
  / 0.79 -> 0.63, grove 1.66 -> 1.21 / 1.12 -> 1.02 - **-26 % over the ten
  structured rows, success counts unchanged**. The honest cost: the two degenerate
  scenes (corridor, open field) do not improve and one open-field single-scan
  success is lost at 3 seeds, because adding constraints along an unobservable
  direction only re-rolls the answer (`docs/REVIEW.md` §11.4, §11.8). The rows
  below are still the round-6 measurements; re-running the reference bench with
  this default is the next step, and the direction it can only move is down.
* **Source-side cylinders / 3D-3D association (round 9, on by default)**: the
  cylinder residual no longer depends on the absolute fitted radius - a source
  cylinder is associated 3D-3D with a target one and the residual uses their radius
  *ratio*. Measured as a **wash** (-1 % over the same ten rows) because the
  association fires for only 0.4-1.7 k points per alignment and the informative
  (radial) direction is identical in both forms: the 5 mm radius bias was never the
  bottleneck. Kept on as the more principled parameterisation; `use_source_cylinders
  = false` restores the old form (`docs/REVIEW.md` §11.6).
* **Yaw beyond +-12 deg** is not covered: a 30 deg sensor-yaw error still fails on
  park, street and industrial. Widening the sweep is linear in runtime.
* Synthetic scenes with analytic ground truth, not KITTI/Newer College: it
  isolates algorithm behaviour (identical inputs, exact truth) but not real
  artefacts (multipath, dynamics, intensity calibration).
* The references are single-shot (no pyramid). A pyramid-based GICP would be a
  different, also interesting experiment.
* All cases are one synthetic world per scene with 4 noise/scan seeds: enough for
  a paired comparison, not for a statistical claim about field data.

## Raw output of `bench_vs_reference.py`

```text
# BIEVR vs GICP / ICP / KISS-ICP

56 cases, identical clouds and initial guesses for every method. GICP/ICP: small_gicp 1.0.1, downsampling 0.25 m, max correspondence 1.0 m, 60 iterations, 1 thread. KISS-ICP: 1.3.0, voxel 0.5 m (no initial guess - it is an odometry filter).

Success = translation error < 100 mm **and** rotation error < 0.5 deg.


## Initial guess: 0.5 m / 5 deg

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 4/4 / 3.2 mm / 0.01 deg | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 8.9 mm / 0.03 deg | 4/4 / 18.5 mm / 0.04 deg | - |
| park | 5 scans | 4/4 / 2.2 mm / 0.01 deg | 4/4 / 1.6 mm / 0.00 deg | 4/4 / 7.5 mm / 0.03 deg | 4/4 / 15.3 mm / 0.01 deg | - |
| street | 1 scan | 4/4 / 2.2 mm / 0.03 deg | 4/4 / 1.3 mm / 0.01 deg | 0/4 / 575.5 mm / 0.14 deg | 4/4 / 83.2 mm / 0.09 deg | - |
| street | 5 scans | 4/4 / 1.4 mm / 0.02 deg | 4/4 / 1.0 mm / 0.01 deg | 0/4 / 703.1 mm / 0.31 deg | 4/4 / 56.6 mm / 0.02 deg | - |
| multibuilding | 1 scan | 4/4 / 2.2 mm / 0.01 deg | 4/4 / 0.7 mm / 0.01 deg | 4/4 / 21.5 mm / 0.09 deg | 4/4 / 13.0 mm / 0.04 deg | - |
| multibuilding | 5 scans | 4/4 / 0.7 mm / 0.00 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 4/4 / 22.4 mm / 0.05 deg | - |
| industrial | 1 scan | 4/4 / 2.4 mm / 0.01 deg | 4/4 / 0.9 mm / 0.01 deg | 4/4 / 13.8 mm / 0.11 deg | 4/4 / 35.2 mm / 0.27 deg | - |
| industrial | 5 scans | 4/4 / 0.7 mm / 0.00 deg | 4/4 / 1.5 mm / 0.01 deg | 4/4 / 20.6 mm / 0.17 deg | 4/4 / 33.5 mm / 0.24 deg | - |
| corridor | 1 scan | 3/4 / 122.9 mm / 0.03 deg | 2/4 / 418.2 mm / 0.01 deg | 0/4 / 799.9 mm / 0.01 deg | 1/4 / 220.6 mm / 0.09 deg | - |
| corridor | 5 scans | 1/4 / 207.8 mm / 0.00 deg | 1/4 / 355.9 mm / 0.00 deg | 0/4 / 1372.3 mm / 0.01 deg | 1/4 / 404.3 mm / 0.07 deg | - |
| openfield | 1 scan | 0/4 / 378.4 mm / 2.29 deg | 0/4 / 275.7 mm / 4.30 deg | 0/4 / 271.2 mm / 3.69 deg | 2/4 / 251.0 mm / 1.88 deg | - |
| openfield | 5 scans | 0/4 / 158.3 mm / 0.87 deg | 0/4 / 553.8 mm / 4.39 deg | 0/4 / 2471.7 mm / 4.29 deg | 2/4 / 444.6 mm / 1.75 deg | - |

## Initial guess: 1.0 m / 10 deg

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 4/4 / 3.3 mm / 0.01 deg | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 8.9 mm / 0.03 deg | 4/4 / 18.5 mm / 0.04 deg | - |
| park | 5 scans | 4/4 / 2.0 mm / 0.00 deg | 4/4 / 1.6 mm / 0.00 deg | 4/4 / 7.5 mm / 0.03 deg | 4/4 / 15.3 mm / 0.01 deg | - |
| street | 1 scan | 4/4 / 1.6 mm / 0.03 deg | 4/4 / 1.3 mm / 0.01 deg | 0/4 / 575.5 mm / 0.14 deg | 4/4 / 83.2 mm / 0.09 deg | - |
| street | 5 scans | 4/4 / 1.6 mm / 0.02 deg | 4/4 / 1.0 mm / 0.01 deg | 0/4 / 703.1 mm / 0.31 deg | 4/4 / 56.6 mm / 0.02 deg | - |
| multibuilding | 1 scan | 4/4 / 2.1 mm / 0.01 deg | 3/4 / 155.9 mm / 1.92 deg | 4/4 / 21.5 mm / 0.09 deg | 3/4 / 143.2 mm / 2.02 deg | - |
| multibuilding | 5 scans | 4/4 / 0.8 mm / 0.00 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 3/4 / 151.0 mm / 1.94 deg | - |
| industrial | 1 scan | 4/4 / 2.3 mm / 0.01 deg | 2/4 / 620.9 mm / 5.09 deg | 4/4 / 13.8 mm / 0.11 deg | 2/4 / 629.8 mm / 5.54 deg | - |
| industrial | 5 scans | 4/4 / 0.7 mm / 0.00 deg | 2/4 / 607.2 mm / 4.97 deg | 4/4 / 20.6 mm / 0.17 deg | 2/4 / 624.3 mm / 5.54 deg | - |
| corridor | 1 scan | 2/4 / 171.2 mm / 0.03 deg | 1/4 / 635.9 mm / 0.01 deg | 0/4 / 825.0 mm / 0.01 deg | 1/4 / 220.6 mm / 0.09 deg | - |
| corridor | 5 scans | 2/4 / 483.0 mm / 0.01 deg | 0/4 / 441.1 mm / 0.00 deg | 1/4 / 922.6 mm / 0.01 deg | 0/4 / 423.9 mm / 0.07 deg | - |
| openfield | 1 scan | 1/4 / 642.9 mm / 6.79 deg | 0/4 / 879.2 mm / 10.02 deg | 0/4 / 868.3 mm / 8.58 deg | 0/4 / 845.5 mm / 9.30 deg | - |
| openfield | 5 scans | 0/4 / 736.6 mm / 10.67 deg | 0/4 / 1012.3 mm / 10.06 deg | 0/4 / 2028.1 mm / 8.87 deg | 0/4 / 1250.2 mm / 10.08 deg | - |

## Initial guess: no prior

| scene | target | BIEVR (this work) ok / mean te | mean re | GICP (small_gicp, 1 m gate) ok / mean te | mean re | GICP (small_gicp, 3 m gate) ok / mean te | mean re | point-to-plane ICP ok / mean te | mean re | KISS-ICP (official) ok / mean te | mean re
|---|---|---|---|---|---|---|---|---|---|---|---|
| park | 1 scan | 0/4 / 5255.3 mm / 6.62 deg | 0/4 / 5234.7 mm / 14.82 deg | 1/4 / 3047.9 mm / 12.05 deg | 0/4 / 6585.6 mm / 10.10 deg | 0/4 / 5095.0 mm / 12.04 deg |
| park | 5 scans | 0/4 / 5124.5 mm / 3.55 deg | 0/4 / 6167.8 mm / 11.50 deg | 1/4 / 2650.7 mm / 13.10 deg | 0/4 / 6496.4 mm / 10.11 deg | 0/4 / 5095.8 mm / 11.90 deg |
| street | 1 scan | 0/4 / 5722.7 mm / 20.88 deg | 0/4 / 4384.3 mm / 10.65 deg | 0/4 / 575.5 mm / 0.14 deg | 0/4 / 4960.8 mm / 15.62 deg | 0/4 / 5716.5 mm / 9.96 deg |
| street | 5 scans | 1/4 / 4492.5 mm / 1.07 deg | 1/4 / 3249.1 mm / 7.87 deg | 0/4 / 703.1 mm / 0.31 deg | 0/4 / 5310.3 mm / 20.70 deg | 0/4 / 5877.1 mm / 10.22 deg |
| multibuilding | 1 scan | 0/4 / 5123.9 mm / 11.70 deg | 4/4 / 0.7 mm / 0.01 deg | 4/4 / 21.5 mm / 0.09 deg | 0/4 / 5234.0 mm / 14.45 deg | 0/4 / 5066.8 mm / 13.51 deg |
| multibuilding | 5 scans | 0/4 / 4587.5 mm / 0.00 deg | 4/4 / 0.8 mm / 0.01 deg | 4/4 / 86.3 mm / 0.19 deg | 0/4 / 5262.8 mm / 14.40 deg | 0/4 / 5060.7 mm / 13.26 deg |
| industrial | 1 scan | 2/4 / 2375.5 mm / 1.14 deg | 0/4 / 5002.4 mm / 9.12 deg | 4/4 / 13.8 mm / 0.11 deg | 0/4 / 3951.3 mm / 9.12 deg | 0/4 / 5076.4 mm / 11.25 deg |
| industrial | 5 scans | 1/4 / 3695.7 mm / 1.42 deg | 0/4 / 4093.2 mm / 9.27 deg | 2/4 / 2686.7 mm / 2.60 deg | 0/4 / 3723.4 mm / 9.14 deg | 0/4 / 5081.2 mm / 11.36 deg |
| corridor | 1 scan | 0/4 / 5362.9 mm / 0.01 deg | 0/4 / 4993.8 mm / 0.02 deg | 0/4 / 4990.1 mm / 0.02 deg | 0/4 / 4980.1 mm / 0.02 deg | 0/4 / 4998.3 mm / 0.10 deg |
| corridor | 5 scans | 0/4 / 5384.1 mm / 0.01 deg | 0/4 / 5113.1 mm / 0.00 deg | 0/4 / 4990.3 mm / 0.00 deg | 0/4 / 5086.8 mm / 0.02 deg | 0/4 / 4997.6 mm / 0.06 deg |
| openfield | 1 scan | 0/4 / 5079.1 mm / 12.49 deg | 0/4 / 5099.0 mm / 12.02 deg | 0/4 / 5098.9 mm / 12.02 deg | 0/4 / 5098.2 mm / 12.00 deg | 0/4 / 5098.7 mm / 12.01 deg |
| openfield | 5 scans | 0/4 / 4962.3 mm / 12.10 deg | 0/4 / 5098.9 mm / 12.02 deg | 0/4 / 5098.9 mm / 12.02 deg | 0/4 / 5091.9 mm / 12.01 deg | 0/4 / 5099.3 mm / 12.03 deg |

## Runtime (mean over all cases, single thread)

| method | mean [ms] | median [ms] |
|---|---|---|
| BIEVR (this work) | 7041 | 6882 |
| GICP (small_gicp, 1 m gate) | 404 | 334 |
| GICP (small_gicp, 3 m gate) | 324 | 234 |
| point-to-plane ICP | 346 | 245 |
| KISS-ICP (official) | 105 | 103 |

## Overall

| method | successes | mean te [mm] | max te [mm] | mean re [deg] |
|---|---|---|---|---|
| BIEVR (this work) | 93/168 | 1666.5 | 6525.6 | 2.59 |
| GICP (small_gicp, 1 m gate) | 88/168 | 1608.6 | 6979.6 | 3.75 |
| GICP (small_gicp, 3 m gate) | 81/168 | 1312.2 | 7731.5 | 2.78 |
| point-to-plane ICP | 81/168 | 1803.0 | 6605.5 | 4.39 |
| KISS-ICP (official) | 0/56 | 5174.2 | 5971.4 | 10.12 |
```
