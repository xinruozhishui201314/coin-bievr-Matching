# The BIEVR registration model

This document derives what the library computes. It is the reference for the
header comments and for the review in [REVIEW.md](REVIEW.md).

The implementation is a re-factoring of ETH Zurich's
[COIN-BIEVR](https://github.com/ethz-asl/COIN-BIEVR) (BIEVR-LIO + COIN) into a
standalone point-cloud registration module: same residual model, no IMU, no
Ceres/TBB/OpenCV/glog, no ROS, plus a multi-resolution solver, a
loop-closure initialisation search, and degeneracy analysis.

## 1. Why not plain point-to-plane ICP?

Classic ICP compares a point to *points*. LiDAR returns are quantised in rings
and azimuth, so two scans of the same surface never sample the same positions:
at 20 m a ground ring spacing of 1-3 m gives nearest-neighbour distances of
about that size even at the exact solution (measured: 0.46 m mean on our
building submap, see `docs/REVIEW.md`). The error metric is therefore dominated
by sampling, not by misalignment.

BIEVR instead compares a point to a **local surface patch**, represented as a
small *height image* aligned with the patch's plane. A patch is built from all
points that fall into a voxel, so it integrates many rings and many scans. The
residual of a query point is its signed distance to that patch:

```
r = p_img.z - I(u, v)
```

* `p_img = T_C_W * p` : the query point in the voxel's *image frame*
  (z along the patch normal),
* `(u, v) = (p_img.x / pixel, p_img.y / pixel)` : its pixel coordinates,
* `I(u, v)` : bilinear interpolation of the (smoothed) height image.

This is a point-to-plane distance, but with a per-pixel plane offset, so a
*curved* or locally rough surface is modelled correctly, and the gradient of
`I` is available for the Jacobian. Averaging over a patch also suppresses
range noise. That is what makes the accuracy in `REVIEW.md` possible.

## 2. Voxel map construction

### 2.1 Plane and image frame

For every voxel of side `voxel_size` (0.25 m by default) accumulate

```
n = sum p,  S = sum p p^T
```

and eigen-decompose the covariance `S/n - (n/n)(n/n)^T = V diag(l0,l1,l2) V^T`
with `l0 <= l1 <= l2`. The patch normal is `e0` and the plane passes through the
centroid. Two acceptance tests decide whether the patch is usable:

```
planar  =  l0 < 0.15 * l1            (thin: it is a surface, not a blob)
       and l1 > 0.02 * l2            (2-D: it is not a single line)
```

The second test is an addition over the reference implementation and matters a
lot for scan-to-scan registration: at grazing incidence a voxel is crossed by a
single LiDAR ring only, so its points are *collinear*. PCA then reports
`l0 ~ noise^2 << l1`, the "plane" is accepted by the thinness test, but the
normal is arbitrary in the plane perpendicular to the line. Such patches
produced 0.2-0.5 m random residuals in our early tests (see `REVIEW.md`,
"collinear patch bug").

The image frame is chosen from `e0, e1, e2` with a deterministic sign
convention (the normal points towards +z of the world frame when possible),
origin at the centroid, so that

```
p_img = T_C_W p,      C = image frame, W = map (world) frame.
```

### 2.2 Height image and intensity image

The voxel's 8 corners are projected into the plane; the resulting 2-D bounding
box, expanded by a one pixel margin and divided by `pixel_size` (0.05 m), gives
an image of typically 10x10-14x14 pixels. The projection of the points gives

```
bump_img(v,u)     += height             (accumulated as a weighted mean)
weights(v,u)      += 1                  (validity mask)
intensity_img(v,u)+= intensity          (COIN's photometric layer)
intensity_weights += 1
```

`bump_img` is then Gaussian-smoothed **with the mask** (a normalised
convolution: only valid pixels contribute, and the kernel is renormalised by
the accumulated mask weight of the neighbourhood). Smoothing is what makes the
bilinear interpolation of `I` and its gradient well defined between the sparse
samples, and what fills the holes the rings leave.

Points outside the image (which can happen because the plane is a fit, not an
exact plane) are clipped; pixels that no point hit stay invalid and are skipped
by the sampler. Both are cheap, local, and keep the residual distribution clean.

### 2.3 Intensity

The intensity channel is COIN's addition to BIEVR. For every point it stores
the reported intensity in the same pixel grid. The photometric residual

```
r_I = w_I * (I_scan - I_map(u,v)),      w_I = 0.0015   (intensities in [0,255])
```

carries the "texture" information that geometry alone lacks: a flat wall, a
park lawn, or a corridor floor constrains no in-plane translation geometrically,
but their reflectance pattern does. It is the reason COIN-BIEVR claims
robustness in vegetated/open scenes, and it is why the library measures the
*photometric structure* of a patch (see §5).

Because the weight is calibrated for 0-255 intensities, the library rescales
both clouds with robust 5 %/95 % percentiles by default
(`setNormalizeIntensity(true)`). That also absorbs a global gain/bias mismatch
between two sensors. A *range-dependent* intensity model (raw Ouster returns,
for instance) must be compensated before registration - that is preprocessing,
and COIN-BIEVR does it in its `intensity_projector` stage; see
`PipelineConfig::intensity_max_range` for the cheap alternative of restricting
the photometric term to close ranges.

## 3. The cost function

With the pose `T` (source sensor frame -> target/map frame) both residuals share
the same Jacobian block, so they are accumulated in a single loop over the
source points:

```
cost(T) = (1/N) * sum_i [ rho_g(r_g,i) + rho_I(r_I,i) ]
```

`rho` is a robust loss (`LossType`):

| loss | rho(r) | comment |
|---|---|---|
| Geman-McClure (default) | `0.5 r^2 / (1 + r^2/delta^2)` | saturating, bounded by `0.5 delta^2` |
| Huber | `0.5 r^2` if `|r| <= delta`, else `delta(|r| - delta/2)` | upstream's choice |

Using a saturating loss is not cosmetic. In Huber, an unmatched point simply
disappears from the sum, so the cost changes discontinuously when a
correspondence appears or disappears - exactly what happens while a pyramid
level pulls a badly initialised cloud into place. Geman-McClure charges *every*
point at most `0.5 delta^2`, so the objective stays continuous, and the solver
can compare hypotheses fairly. `LossType::kHuber` is kept to reproduce the
upstream behaviour.

## 4. Jacobian

The update is right-multiplied (`T <- T Exp(xi)`), so `xi` is expressed in the
*source sensor frame*:

```
p_W = R p + t,        dp/dxi = [ -R [p]_x   R ]
```

For the geometric residual

```
r_g = e3^T T_C_W p_W - I(u,v),   u = e1^T T_C_W p_W / px,  v = e2^T T_C_W p_W / px
```

hence with `J_p = dp/dxi`

```
J_g = (T_C_W J_p).row(2)  -  (1/px) * ( I_u * (T_C_W J_p).row(0) + I_v * (T_C_W J_p).row(1) )
```

where `I_u`, `I_v` are the bilinear-interpolation gradients of the smoothed
image (in pixels). The photometric residual only depends on `u, v`:

```
J_I = -(w_I / px) * ( I_u^I * (T_C_W J_p).row(0) + I_v^I * (T_C_W J_p).row(1) )
```

Normal equations, with the IRLS weight `w = rho'(r)/r`:

```
H = sum_i w_i J_i^T J_i,     b = sum_i w_i J_i^T r_i,     delta = -H^{-1} b
```

Both `H` and `b` are divided by `N` so that the cost is a mean loss and
comparable across pyramid levels, hypothesis candidates and scenes. The exact
agreement between `-b` and a central finite difference of the cost is a unit
test (`jacobian_matches_finite_differences`).

Correspondence validity: the code looks up the voxel containing the point and,
if it is empty, the closest of the 6 face neighbours (BIEVR's "nearest observed
voxel"); the voxel must be planar and the pixel must be valid. Points without a
correspondence contribute the saturation value of the loss and no Jacobian.

## 5. Levenberg-Marquardt with degeneracy handling

The damped step is solved in unit-consistent scaled coordinates,

```
S = diag(1/L, 1/L, 1/L, 1, 1, 1),        L = mean range of the source cloud
H_s = S H S,   b_s = S b,   (H_s + lambda I) y = -b_s,   delta = S y
```

`L` is the lever arm that converts a rotation into a displacement; without it
the rotational and translational eigenvalues of `H` are not comparable (a 10 m
range point has a 10x larger rotational Jacobian), and any threshold on the raw
eigenvalues is meaningless. This scaling is equivalent to solving the original
system (it is the same quadratic form in different coordinates), it just makes
the damping and the analysis invariant under a change of units.

For every eigen-direction of `H_s`:

* eigenvalue `<= degeneracy_eigen_ratio * lambda_max` (default `1e-4`): the
  direction is *unobservable*; the update along it is skipped, so the estimate
  keeps the initial guess instead of drifting. This replaces the IMU prior that
  upstream uses to pin those directions.
* eigenvalues are reported normalised by `lambda_max` (`getDegeneracyEigenvalues`),
  together with the number of weak directions (default ratio `1e-2`), the
  condition number and the eigenvectors mapped back to the tangent space. A
  loop-closure verifier should reject a result when `num_weak` is large - that
  is the honest answer for a corridor or an open field (`REVIEW.md`, degeneracy
  table).

The LM loop uses the gain-ratio update rule on `lambda`, and a step is accepted
only if the cost strictly decreases; convergence is declared when the step and
the relative cost change are below the tolerances, or when no damped step
decreases the cost any more.

## 6. Multi-resolution (coarse to fine)

The residual is only informative once a query point falls into the *right*
voxel and pixel, so a single-resolution solve has a small convergence basin (the
point-to-plane residual of a flat ground plane is zero for any in-plane offset -
a park is genuinely unobservable in plane at coarse resolution).

The pipeline therefore builds a pyramid of voxel maps (default: 0.25 m, 0.5 m, 1.0 m,
2.0 m, with the pixel size scaled to keep 10 px per voxel) and solves from the
coarsest to the finest. The coarse levels turn "wrong voxel" into "same voxel,
large residual", which the saturating loss can still push downhill. The number
of levels is capped automatically so that a level never has voxels larger than
1/8 of the target's bounding-box diagonal, and the photometric term is used only
on the two finest levels (`intensity_max_level`): on a 2 m voxel the intensity
image is averaged over metres and biases the estimate.

`docs/REVIEW.md` (sections 5.1 and 5.5) shows the measured effect. With the
four-level 0.25 m pyramid a park single scan converges 5/5 from 2 m / 20 deg,
and from a 1 m / 10 deg prior the mean error is 2.9 mm against 277 mm for the
single-resolution 0.5 m baseline; a building 5-scan submap is 5/5 in all ten
basin rows.

### 6.1 Multi-scale correspondence cascade

The correspondence search itself can be cascaded: a source point that finds no
valid pixel in the map of level `l` may fall back to the maps of levels
`l+1 .. l+c-1` (`correspondence_cascade = c`). This lifts the coverage a lot
(park 5-scan 0.15 -> 0.43, building 0.32 -> 0.66) but is **off by default**,
because a coarse patch is a smooth surrogate of the surface: its height image
carries a larger curvature error, so using it in the final linearisation biases
the estimate (building submap 1.3 mm -> 21 mm at c = 3). When enabled the
pipeline clamps it to the basin levels (`l >= 1`), where the extra coverage
widens the basin without touching the final accuracy.

## 7. Initial-guess search (loop closure)

When the relative pose is unknown (loop closure without a prior), the pipeline
can score a batch of hypotheses `T_guess * Exp([0,0,yaw,dx,dy,dz])` over a yaw
sweep and a translation box on the **coarsest** level with a small subsample,
rank them by mean robust cost, and refine the best `max_hypotheses` through the
full pyramid. Refinement is the expensive part, so keeping it to 1-3 candidates
keeps the total time in the same order as a single alignment (about 1 s for 243
hypotheses + 2 refinements on a 600 k point submap).

## 8. Validity and quality metrics

A registration that converged is not necessarily correct, so the library reports:

| metric | meaning | typical good value |
|---|---|---|
| `correspondence_ratio` | fraction of source points with a map correspondence | park 0.25, building 0.37 (5-scan submap at 0.25 m); park 0.08, building 0.14 (single scan) |
| `effective_points` | absolute number of correspondences | > 1000 |
| `final_cost` | mean robust loss at the solution | 0.0032 (building) - 0.0038 (park) |
| `cost_ratio` | finest-level final/initial cost | < 0.9 when the fine level refined; ~1 when it stagnated |
| `inlier_ratio` | fraction of transformed source points within `inlier_threshold` of a target point | 0.5-0.9 |
| `fitness_score` | mean nearest-neighbour distance | scene dependent (0.15-0.5) |
| `num_weak` / `condition_number` | observability | 0 / < 1e3 for a well constrained scene |
| `valid` | converged AND enough correspondences | - |

`inlier_ratio`/`fitness_score` are nearest-neighbour metrics and are therefore
*quantised by the target's sampling* (see §1); they are useful as relative
scores and as a "did it fail catastrophically" check, not as an accuracy
measure. `correspondence_ratio`, `final_cost`, `cost_ratio` and `num_weak` are
the discriminative signals *relative to the configuration* - note that the ratio
drops when the voxel gets finer (a 0.25 m park single scan reports 0.08 and is
correct, see `REVIEW.md` section 6.1). In the benchmark every failure showed
`correspondence_ratio` 0.13-0.30 against 0.36-0.54 for successes at the old
0.5 m default, and every
failure in a degenerate scene showed `num_weak >= 1`.
