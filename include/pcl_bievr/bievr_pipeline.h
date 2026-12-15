// SPDX-License-Identifier: BSD-3-Clause
//
// BIEVR registration pipeline: map construction, multi-resolution (coarse to
// fine) robust alignment, optional initial-guess search and result validation.
//
// This is the engine behind both front ends
//   * `pcl::BIEVRRegistration`  (PCL `Registration` interface), and
//   * `bievr::Registration`      (Eigen-only facade, no PCL required).
// It is PCL independent: the inputs are plain 3xN point matrices plus optional
// per-point intensities.
//
// Why a pipeline and not just the LM solver (bievr_solver.h)?
//   * A single-resolution solve has a small convergence basin: the point-to-plane
//     residual is only informative while the points already fall into the right
//     voxel/pixel. A coarse level (larger voxels, larger pixels) widens the
//     basin, and the fine level recovers the accuracy.
//   * Loop-closure matching starts without a trustworthy prior, so the pipeline
//     can score a set of yaw/translation hypotheses on the coarse level and
//     refine only the best ones.
//   * Downstream code needs to know *whether* to trust the result (degeneracy,
//     correspondence ratio, inlier ratio, fitness score), which the solver alone
//     cannot answer.

#ifndef PCL_BIEVR_BIEVR_PIPELINE_H_
#define PCL_BIEVR_BIEVR_PIPELINE_H_

#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include "pcl_bievr/bievr_common.h"
#include "pcl_bievr/bievr_cylinder.h"
#include "pcl_bievr/bievr_point_plane.h"
#include "pcl_bievr/bievr_solver.h"
#include "pcl_bievr/bievr_voxel_map.h"

namespace bievr {

/// Diagnostics of one pyramid level.
struct LevelReport {
  int level = 0;           ///< 0 = finest
  double voxel_size = 0.0; ///< [m]
  double pixel_size = 0.0; ///< [m]
  double loss_delta = 0.0; ///< robust threshold used at this level [m]
  int map_voxels = 0;      ///< observed voxels of the target map
  int source_points = 0;   ///< points the solver ran on
  int iterations = 0;
  bool converged = false;
  bool valid = false;
  double initial_cost = 0.0;   ///< mean robust loss at the level entry pose
  double final_cost = 0.0;     ///< mean robust loss at the level exit pose
  double correspondence_ratio = 0.0;
  int effective_points = 0;
  bool pose_stable = false;  ///< see SolverResult::pose_stable
  /// Correspondence-type histogram of the level's last linearisation; all zeros
  /// unless PipelineConfig::count_correspondences is set.
  CorrespondenceCounts counts;
};

/// Speed/accuracy operating points. `kAccurate` is the default (every knob at its
/// measured-best value); the faster presets trade a *measured* amount of accuracy
/// for wall clock, see docs/REVIEW.md 12.
enum class PipelinePreset { kAccurate = 0, kBalanced = 1, kRealtime = 2 };

/// Declared before PipelineConfig so that its members can use it.


struct PipelineConfig {
  /// Operating point. `align()` expands it into the knobs below before it looks
  /// at them, so set `preset` *first* and do not mix it with manual overrides of
  /// the same knobs (the preset wins). To start from a preset and then override
  /// one knob, build the config with makePreset() and edit it: the returned
  /// config is already expanded.
  PipelinePreset preset = PipelinePreset::kAccurate;

  /// Expand `preset` into the knobs and reset `preset` to kAccurate.
  void expandPreset();
  /// A config with `which` already expanded (ready for manual overrides).
  static PipelineConfig makePreset(PipelinePreset which);
  /// The **pure COIN-BIEVR** operating point: `which` expanded and then every
  /// model that is *not* part of COIN-BIEVR switched off - no cylinder
  /// clustering (`use_cylinders`), no source cylinders and no per-point k-NN
  /// plane (`use_point_planes`). What remains is exactly the paper's machinery:
  /// the plane-aligned height image, the intensity image, the voxel-plane
  /// fallback (`plane_fallback_weight`) and the optional unstructured fallback
  /// (`line_weight`, still 0 by default - see docs/REVIEW.md 28.5 for why it is a
  /// trade and not a free win). This is a first-class configuration, not a test
  /// hack: the models it disables are documented additions to the paper.
  static PipelineConfig makePureCoinBievr(PipelinePreset which);

  // ---------------------------------------------------------------- map geometry
  /// Voxel edge at the finest level [m]. COIN-BIEVR uses 0.5 m; the sweeps in
  /// docs/REVIEW.md show that 0.25 m is 2-4x more accurate for the same scan
  /// pairs (the 0.25 m patches that survive the min-points test are the well
  /// sampled ones) while the pyramid keeps the basin, so 0.25 m is the default.
  /// Use 0.5 m for very sparse clouds (e.g. 16/32 beam sensors).
  double voxel_size = 0.25;
  /// Image pixel edge at the finest level [m]. COIN-BIEVR uses voxel_size / 10.
  double pixel_size = 0.025;
  /// Number of pyramid levels (0.25 / 0.5 / 1.0 / 2.0 m by default).
  int num_levels = 4;
  /// Coarse voxel = voxel_size * level_scale^level (pixel size keeps the ratio).
  double level_scale = 2.0;
  /// Number of pyramid levels that the solver sees as a *correspondence cascade*
  /// at every level (1 = only the level's own map). For a source point without a
  /// usable patch in the level's map, the next coarser map is tried, which keeps
  /// sparsely sampled points in the problem while preserving the accuracy of the
  /// fine patches. 3 means "fine / medium / coarse" at the finest level; the maps
  /// already exist as pyramid levels, so this costs no extra build time.
  /// A cascade raises the correspondence ratio a lot (park 0.15 -> 0.43,
  /// building 0.32 -> 0.66) but *biases* the estimate, because a coarser patch
  /// carries a larger curvature/quantisation error (measured: building single
  /// scan 3 mm -> 43 mm, building submap 1.3 mm -> 21 mm). It is therefore off by
  /// default - with a 0.25 m finest level the accuracy gain of the fine patches
  /// is worth more than the extra correspondences - and is never applied to the
  /// finest level (it only widens the basin of levels >= 1).
  int correspondence_cascade = 1;
  /// Gaussian smoothing radius (in pixels) of the height/intensity images. The
  /// masked smoothing is what gives a patch a *support* larger than its occupied
  /// pixels: with radius 1 the interpolant is defined on 3x3 pixels (0.075 m at
  /// the default 0.25 m / 0.025 m level), with radius 2 on 5x5. A single scan is
  /// sparsely sampled relative to a 2.5 cm pixel, so the larger support raises
  /// the correspondence ratio and lowers the noise of the *interpolant*.
  /// Default 2: with the polish stage and the 60 k source budget it is better on
  /// every scene measured (park 5-scan 4.33 -> 1.91 mm, park 1-scan 2.82 -> 3.24,
  /// multi-building submap 1.64 -> 0.67, street 1.87 -> 1.07, industrial
  /// 1.58 -> 1.04, all at a 0.5 m / 5 deg prior over 8 seeds). With the old
  /// 30 k budget and no polish, radius 1 was the better choice - the two knobs
  /// interact, re-measure if you change one of them.
  int smooth_radius = 2;
  /// Weight each return by min(0.5, 1/range) in the bump-image update
  /// (VoxelMapConfig::weight_by_range). The upstream COIN-BIEVR configuration
  /// ships this ON (`map.weighted: True` in its params.yaml); this library keeps it
  /// OPT-IN because it was never part of a measured default here, and it changes
  /// the map (i.e. it is map-affecting, not a per-frame knob): see
  /// docs/REVIEW.md 29.6 for the measurement.
  bool weight_by_range = false;
  /// Soft prior towards the guess the caller passes in. The residual is the
  /// SE(3) tangent of T_guess^-1 * T, so a translation weight of w adds
  /// 0.5 * w * |dt|^2 / n to the mean loss - i.e. the term competes with the
  /// *mean* point residual, not with their sum (see SolverConfig). 0 = off, which
  /// is the previous behaviour for every caller.
  ///
  /// Use it when the caller genuinely trusts its prior (odometry), to stop the
  /// estimator wandering into a wrong basin. It does *not* resolve an ambiguous
  /// scene: with a 180 deg prior error a weight of 100 pulls the translation back
  /// to 17 mm while the rotation stays 169 deg off, and the result then reports
  /// valid - the term wins by overriding the data, not by finding a better match.
  /// The measured table (30 / 45 / 90 / 180 deg prior errors, w = 0/1/10/100) is
  /// in docs/REVIEW.md 24.4; keep it off for a verifier without a prior.
  double prior_translation_weight = 0.0;
  /// Rotation axis of the same term [1], see prior_translation_weight.
  double prior_rotation_weight = 0.0;

  /// Weight of the plane-only fallback (see SolverConfig::plane_fallback_weight).
  /// The residual is the point-to-plane distance to the finest patch that
  /// contains the point, used for the points whose pixel is not resolved - which
  /// at a 2.5 cm pixel is the *majority* of a sparse scan. Measured (3 trials,
  /// 128x1024, 2 cm noise): the correspondence ratio goes 0.08 -> 0.33 (park
  /// single scan), 0.14 -> 0.49 (street), 0.06 -> 0.14 (multi-building),
  /// 0.18 -> 0.46 (industrial), and the error improves or is neutral almost
  /// everywhere: street single scan from a 0.5 m prior 11.9 -> 7.3 mm, street
  /// submap 5.4 -> 4.0 mm, multi-building submap 1.5 -> 0.9 mm, industrial
  /// single scan 2.1 -> 1.7 mm. 0 disables the term.
  double plane_fallback_weight = 0.5;
  /// Weight of the *unstructured* (point-to-line / point-to-blob) fallback, used
  /// where no planar patch exists at all - grass, foliage, trunks, poles, rubble.
  /// This is the scene type a point-to-plane model cannot represent, and the
  /// fallback is the only term that keeps those points in the problem: a 1-D
  /// voxel (trunk/pole/scan ring) gives an exact point-to-line residual along the
  /// two axes perpendicular to it, a blob voxel gives a (biased) point-to-centroid
  /// one. 0 disables it.
  ///
  /// ON by default since round 27 (`docs/REVIEW.md` 29). The reference
  /// implementation drops a point that resolves no pixel, which leaves 30-52 % of
  /// a sparse scan out of the problem entirely; this term is the closest thing the
  /// paper's own machinery offers for those points. It is guarded rather than
  /// trusted: only where no planar patch exists, only on the finest level, only
  /// for voxels with enough points, and only for residuals inside
  /// `structure_gate_fraction` voxel edges (a line fitted to a voxel's own points
  /// cannot explain a point a quarter edge away). Measured over the 96-case
  /// battery: median 1.908 -> 1.757 mm, valid 86 -> 88, park/1 median -8 %,
  /// park/5 worst case 13.33 -> 4.21 mm (-68 %), grove worst 3.50 -> 2.46 mm; the
  /// corridor's along-axis error grows because that axis is degenerate (its cost
  /// changes by ~10 % in the sixth digit between a correct and a 1.3 m pose), which
  /// is a fusion problem, not a modelling one - see docs/REVIEW.md 29.5.
  double line_weight = 0.5;
  /// Weight of the blob (point-to-centroid) part of the unstructured fallback.
  /// Biased by half a voxel, off by default; see SolverConfig::blob_weight.
  double blob_weight = 0.0;
  /// Weight of the in-plane axis of a 1-D voxel (see SolverConfig::line_perp_weight).
  double line_perp_weight = 0.0;
  /// Reject an unstructured (point-to-line / point-to-centroid) residual larger
  /// than this fraction of a voxel edge; see SolverConfig::structure_gate_fraction.
  double structure_gate_fraction = 0.25;
  /// Diagnostic: fill LevelReport::counts / PipelineResult::counts with which
  /// branch of the correspondence cascade each point took (docs/REVIEW.md 28).
  /// Off by default; it is bookkeeping in the point loop and changes no result.
  bool count_correspondences = false;
  // ------------------------------------------------------------------- cylinders
  /// Extract pole/trunk/pipe cylinders from the target cloud and register the
  /// source points against them (see bievr_cylinder.h and SolverConfig's
  /// cylinder_weight). A plane patch taken from a pole strip is offset from the
  /// true surface by roughly the radius, so a cylinder is both a *better*
  /// residual (unbiased, surface-aligned) and a constraint in a direction
  /// (radial) that a strip's patch cannot express. Off on sparse/small clouds
  /// where no cylinder reaches the extraction gates.
  /// Also a *frame-side* switch: a handle built with the models honours
  /// `false` per frame (see Registration::setUseCylinders and docs/REVIEW.md 27).
  /// Measured cost of leaving it on: 12-25 % of a frame on clouds with poles and
  /// pipes, 0 % on clouds without; 5-25 % of the one-off build, because the
  /// extraction scans the cloud even when it accepts nothing.
  bool use_cylinders = true;
  /// Weight of the point-to-cylinder term. 0.5 rather than 1.0 because the fitted
  /// radius is systematically ~5 % small (a one-sided arc plus *range* noise
  /// biases the curvature inward - measured -5.4 mm on a 12-20 cm pole, see
  /// REVIEW.md 10.4), so the surface residual is used as a radial direction at a
  /// modest weight. Measured effect (0.5 m / 5 deg prior): park single scan
  /// 3.49 -> 2.07 mm, park submap 2.28 -> 2.06, street submap 1.17 -> 0.66,
  /// grove/industrial neutral, multi-building +0.2-0.4 mm (0.55 -> 0.77).
  double cylinder_weight = 0.5;
  /// A source point is assigned to a cylinder only within this surface distance [m].
  /// Loose on purpose (a 5 mm model bias + 2 cm sensor noise needs ~3 sigma); a
  /// facade-dominated project can use 0.05 to stop poles from taking over points
  /// near them (measured: multi-building submap 0.77 -> 0.38 mm, park 2.06 ->
  /// 2.36 mm).
  double cylinder_gate = 0.15;
  /// true: a point inside a cylinder's gate is *only* registered to the cylinder.
  /// This is a priority, not a model comparison on |residual|: the patch of a pole
  /// strip is fitted *to the strip*, so its residual there is small even though its
  /// surface is biased by ~radius. Ranking by residual was measured and is worse
  /// (park submap 2.06 -> 2.79 mm). false: the patch cascade runs first and the
  /// cylinder is only a fallback where no patch exists (multi-building submap
  /// 0.77 -> 0.54 mm, park 2.06 -> 2.84 mm).
  bool cylinder_first = true;
  /// Extract cylinders from the **source** cloud too and associate them with the
  /// target's 3D-3D (axis direction, axis line, radius ratio) instead of trusting
  /// the absolute radius. A source point then keeps its *relative* position on
  /// its own cylinder, r = rho_t(T p) - (r_t / r_s) rho_s(p), which cancels the
  /// extraction's systematic ~5 % radius shrink that the absolute form bakes into
  /// the pose. Adds one extraction over the (single-scan) source.
  bool use_source_cylinders = true;
  /// The 3D-3D association parameters (see bievr_cylinder.h).
  CylinderBindingConfig cylinder_binding;
  /// Give the cylinder term to the *polish* stage as well. Off by default, and
  /// measured: the polish runs at a `polish_loss_delta` of 1 cm, but the cylinder
  /// residual carries the extraction's systematic 3-7 mm radius bias (REVIEW
  /// 10.4), which at that threshold is signal rather than noise. Adding the term
  /// there costs street submap 0.66 -> 1.63 mm, park submap 0.62 -> 1.13 and buys
  /// nothing (pole field 4.76 -> 4.49 mm, both ~0.008 deg). The term keeps its
  /// priority rule in the pyramid, where the basin and the yaw are decided.
  bool cylinder_in_polish = false;
  /// Extraction parameters. `voxel_size` is derived from `voxel_size` unless set.
  CylinderConfig cylinder;
  /// Extraction is skipped entirely on clouds below this size.
  int64_t min_cylinder_points = 1000;
  // -------------------------------------------------------------- point planes
  /// Fit a plane to the k nearest *target points* around every correspondence
  /// that the patch cascade left to the coarse fallback, and register it
  /// point-to-plane (see bievr_point_plane.h). This is the model GICP uses and
  /// the reason a single scan trails it by 0.65-2.4 mm: most points of a sparse
  /// scan never resolve a 2.5 cm pixel, so they live on the fallback, whose
  /// voxel patch is fitted to the voxel's own 5-10 points. The k-NN plane is
  /// fitted to the actual neighbourhood (0.15 m thinning, k = 12, planar by the
  /// same criterion as the map), which is better conditioned exactly there.
  bool use_point_planes = true;
  /// Weight of the k-NN plane term. Coincides with plane_fallback_weight by
  /// design: both are the same regime, only the plane differs, so the term is a
  /// drop-in replacement inside the fallback.
  double point_plane_weight = 0.5;
  /// true: the k-NN plane is tried *before* the voxel-plane fallback, i.e. it
  /// replaces the voxel plane wherever it exists. Measured better on the
  /// structured scenes (multi-building submap 0.54 -> 0.38 mm, street submap
  /// 1.13 -> 0.54) but it *degrades* the two degenerate scenes (corridor submap
  /// 163 -> 278 mm with one success lost, open field submap 191 -> 326 mm with
  /// the last success lost), because there a fallback plane adds information
  /// along the weak direction rather than accuracy. false keeps the shipped
  /// voxel plane wherever it exists and uses the k-NN plane only where the map
  /// has nothing, which is where the win comes from anyway.
  bool point_plane_prefer = false;
  /// The term is used only on maps with a voxel size at or below this [m]; 0 =
  /// the finest level only (voxel_size). Coarse levels keep the shipped model:
  /// their patches are large, so the fallback is rare there, and a biased
  /// fallback at a coarse level moves the *basin*, not just the refinement.
  double point_plane_max_voxel = 0.0;
  /// Index parameters (`thin_leaf`, `k`, `max_radius`, `max_planarity`).
  PointPlaneConfig point_plane;
  /// .. note that PointPlaneConfig::max_planarity defaults to 0.02 and
  /// max_thickness to 0.03 here (stricter than the voxel map's 0.15): a k-NN
  /// neighbourhood spans 0.4-0.5 m instead of one 0.25 m voxel, and with the
  /// map's 0.15 gate the park's foliage passed as "planar" and cost 4x accuracy
  /// (park single scan 2.25 -> 8.26 mm).
  /// The index is skipped on clouds below this size.
  int64_t min_point_plane_points = 2000;

  /// Levels coarser than this are dropped (the finest level is always kept).
  /// 0 = derive it from the target extent: ratio * bbox diagonal. A 4 m voxel
  /// only makes sense if the scene is much larger than 4 m.
  double coarsest_voxel_limit = 0.0;
  double coarsest_voxel_extent_ratio = 0.125;

  /// Thin the *target* to this leaf before integrating it into the pyramid maps
  /// [m]; 0 keeps every point. The patch of a voxel is fitted to the voxel's own
  /// points, so once the cloud is several times denser than the voxel a thinner
  /// cloud gives the same patches for a fraction of the build time - measured:
  /// park single scan, 0.25 m level, 76 k points 151 ms -> 46 k points (0.10 m
  /// leaf) 66 ms -> 27 k points (0.20 m) 21 ms, with the end-to-end error
  /// unchanged to 0.05 mm (docs/REVIEW.md 12.4). Off by default (the accurate
  /// preset keeps the raw cloud).
  double target_thin_leaf = 0.0;

  int min_points_per_voxel = 4;
  bool use_planarity_check = true;
  double planarity_threshold = 0.15;
  double min_inplane_ratio = 0.02;

  /// Upper bound on worker threads for the solver and the map build; 0 uses
  /// std::thread::hardware_concurrency(). Results never depend on this value
  /// (the work is split into a fixed number of chunks).
  int max_threads = 0;

  // -------------------------------------------------------------- source samples
  /// Source thinning leaf at the finest level, as a fraction of voxel_size.
  double source_leaf_scale = 0.5;
  /// Cap on the number of source points per level (deterministic striding).
  /// 60 k over 30 k is worth ~0.3 mm on the multi-building single scan
  /// (1.36 -> 1.10 mm) and costs ~15 % runtime; the coarse levels need the budget
  /// as well, which is why it is a global cap and not a polish-only one.
  int64_t max_source_points = 60000;
  /// Number of source points used to score initial-guess hypotheses.
  int64_t max_search_points = 1500;

  // -------------------------------------------------------------------- intensity
  bool use_intensity = true;
  /// COIN-BIEVR's weight for intensities normalised to [0, 255] (1 / 667).
  double intensity_weight = 0.0015;
  /// Robust 5-95 % rescaling of each cloud to [0, 255] before use. Makes the
  /// solver insensitive to the sensor's intensity units/calibration drift.
  bool normalize_intensity = true;
  /// Use intensity residuals only within this range of the source origin [m];
  /// <= 0 disables the limit.
  double intensity_max_range = 0.0;
  /// Finest pyramid level that also uses the intensity channel. Very coarse
  /// levels average the intensity image over metres, which biases the
  /// photometric residual more than it helps, so the default applies it only to
  /// the finest level(s). Set to num_levels - 1 to use it everywhere.
  int intensity_max_level = 1;
  /// Photometric correspondences are taken from a patch this many pyramid levels
  /// *coarser* than the geometric one (0 = the same patch, the previous
  /// behaviour). A fine patch's intensity image is flat inside a facade pattern,
  /// so its photometric Jacobian vanishes; a patch 2 levels coarser (1 m at the
  /// default 0.25 m level) has 10 cm pixels and still resolves windows, brick
  /// courses and foliage. Only the intensity image and the (u, v) frame come
  /// from the coarse patch - the geometric residual always uses the fine patch.
  /// Measured: non-zero offsets made every scene worse (park 5-scan 2.8 -> 5.0 mm,
  /// building single scan 6.4 -> 18.8 mm at offset 2), because the coarse patch's
  /// (u, v) frame no longer matches the source intensity sampling. Kept as an
  /// option for experimentation, off by default.
  int photometric_level_offset = 0;

  // ------------------------------------------------------------------ estimation
  LossType loss = LossType::kGemanMcClure;
  /// Robust threshold at the finest level [m]. Coarse levels scale it with the
  /// voxel size (a 1 m voxel cannot resolve 5 cm), see loss_delta_scale.
  double loss_delta = 0.1;
  /// loss_delta(level) = loss_delta * (voxel(level) / voxel_size)^loss_delta_scale.
  double loss_delta_scale = 1.0;
  int max_iterations = 30;
  /// Final "polish" stage at the finest level, run after the pyramid converges,
  /// with a tighter robust threshold and its own iteration budget. The robust
  /// threshold is what limits the accuracy floor (a 0.1 m Geman-McClure delta
  /// down-weights residuals beyond ~5 cm, which on a well-conditioned scene is
  /// almost everything the fine level still has to say), but tightening it
  /// *everywhere* shrinks the convergence basin - measured: loss_delta 0.02 for
  /// the whole pyramid loses the 2.0 m / 20 deg prior on every scene (0/4) while
  /// the same threshold applied only as a polish keeps it (4/4). <= 0 disables
  /// the stage.
  double polish_loss_delta = 0.01;
  /// Polish the winning hypothesis only instead of every refinement.
  ///
  /// Off by default: it makes candidate ranking use the *pyramid* cost (one
  /// threshold, identical for every hypothesis) instead of the polished cost,
  /// which is a different ranking quantity and moves individual scenes - measured
  /// (round 13, 3 seeds) park/1 1.36 -> 1.92 mm, multi/1 1.16 -> 1.40 mm, while
  /// park/5 improved 1.45 -> 0.97 mm and the accurate path got 15 % faster
  /// (refinement 813 -> 632 ms on park). Because it changes results it is a
  /// named, documented, off-by-default knob (same rule as the lossy presets), and
  /// the lossy presets turn it on.
  bool polish_winner_only = false;
  /// Iterations of the polish stage.
  int polish_iterations = 15;
  /// Accept the polished pose only if it does not *increase* the pyramid's own
  /// (0.1 m delta) cost on the finest level. The tighter threshold can otherwise
  /// follow a sharp outlier set (measured: park 5-scan 4.3 -> 5.4 mm), while the
  /// well-conditioned scenes improve (multi-building 1.6 -> 0.65 mm).
  bool polish_guard = false;
  /// Hard point-to-plane gate [m]; <= 0 disables it.
  double max_correspondence_distance = 0.0;
  bool use_degeneracy_projection = true;
  double degeneracy_eigen_ratio = 1e-4;

  // -------------------------------------------------------- initial guess search
  /// Score a set of hypotheses around the initial guess on the coarsest level.
  /// Enable this for loop-closure matching without a prior.
  bool search_initial_guess = true;
  /// Half width of the (xyz) translation search box [m]; 0 disables that axis.
  double search_translation = 0.0;
  /// Half width of the yaw search [deg].
  double search_yaw_deg = 12.0;
  /// Number of samples per translation axis (odd; 1 = centre only).
  int search_translation_steps = 1;
  /// Number of yaw samples (1 = centre only).
  int search_yaw_steps = 5;
  /// How many of the best hypotheses are refined through the full pyramid.
  int max_hypotheses = 2;
  /// Level used to *score* the sweep candidates before refining them (0 = the
  /// finest, -1 = auto = level 1). Scoring on the coarsest level alone is blind
  /// to yaw: at 2 m patches a ground-dominated scene is flat in yaw, so the sweep
  /// would prune the very candidate that carries the answer. The final choice
  /// between refined candidates is always made on the finest level's cost.
  int search_score_level = -1;
  /// Run only the sweep candidates whose scoring beats the direct solve by
  /// `search_improvement_margin`, instead of refining them unconditionally. It is
  /// off by default: the level-`search_score_level` cost cannot see a
  /// ground-dominated yaw error (the park's 0.5 m patches are still flat in yaw),
  /// so the on-demand test misses exactly the case the sweep exists for. The cost
  /// of the always-on sweep is one scoring pass plus `max_hypotheses` pyramid
  /// refinements (measured: 1.2 s -> 2.1-3.4 s per alignment).
  bool search_on_demand = false;
  /// The sweep's best candidate must score at least this fraction of the direct
  /// solve's cost on `search_score_level` before the (expensive) full
  /// refinements are run. 0.9 = "10 % better".
  double search_improvement_margin = 0.9;
  /// A refined sweep candidate replaces the direct solve only if its finest-level
  /// cost is at most this fraction of the direct solve's. 1.0 = "any improvement
  /// wins"; a stricter 0.98 was measured to throw away the biggest sweep win
  /// (street single scan 2.3 -> 11.0 mm), because that candidate only beats the
  /// direct solve by ~1.5 % while sitting 8 mm closer to the truth.
  double search_accept_margin = 1.0;
  /// Iterations allowed while scoring a hypothesis.
  int search_iterations = 8;

  // ------------------------------------------------------------------ validation
  /// A 0.25 m finest level gives 0.08-0.15 correspondences on a single scan and
  /// 0.25-0.37 on a submap (a 0.5 m level gives 0.15-0.53). The default accepts
  /// the fine-level range; docs/REVIEW.md lists the recommended per-resolution
  /// gates for a loop-closure verifier.
  double min_correspondence_ratio = 0.05;
  int min_correspondence_count = 200;
  /// Directions with an eigenvalue below this fraction of the largest one are
  /// reported as *weakly* observable (the solver still uses them: only
  /// degeneracy_eigen_ratio freezes a direction).
  double weak_degeneracy_ratio = 1e-2;
  /// Inlier threshold for PipelineResult::inlier_ratio [m].
  double inlier_threshold = 0.2;
  /// Compute the nearest-neighbour metrics (fitness_score / inlier_ratio).
  /// Costs one KD-tree build over the target cloud, so it can be disabled in
  /// tight loops. The correspondence ratio is always available.
  bool compute_fitness_metrics = true;
  /// The metrics thin the target cloud if it has more points than this.
  int64_t max_metric_target_points = 1000000;
};

/// Where the wall clock went. All values are milliseconds; `level_ms` is indexed
/// by pyramid level (0 = finest). A "real-time" budget is dominated by
/// `level_ms[0]` x refinements + `map_build_ms`, which is why both are reported.
struct PipelineTiming {
  /// Wall clock of the target-side build: the pyramid levels, the cylinder
  /// extraction, the k-NN plane index and (when enabled) the metric index all run
  /// as jobs on one worker set, so this is their union, not their sum.
  double map_build_ms = 0.0;
  /// Duration of the individual target-side jobs. They overlap with each other
  /// and are already included in map_build_ms; they are reported for diagnosis,
  /// and must not be added to it.
  double cylinders_ms = 0.0;       ///< target cylinder extraction
  double source_cylinders_ms = 0.0;
  double point_planes_ms = 0.0;    ///< k-NN plane index build
  double refine_ms = 0.0;          ///< the direct pyramid refinement only
  double polish_ms = 0.0;
  double sweep_ms = 0.0;           ///< hypothesis scoring + the candidate refinements
  double metrics_ms = 0.0;         ///< fitness / inlier / nearest-neighbour metrics
  std::vector<double> level_ms;    ///< solve time per level, index 0 = finest
  int num_refinements = 1;         ///< 1 = the direct solve only (no sweep refinement)
};

struct PipelineResult {
  Isometry3d T = Isometry3d::Identity();
  bool converged = false;  ///< the finest level reached a stationary point
  bool valid = false;      ///< converged (strictly) AND enough correspondences
  bool intensity_used = false;
  int iterations = 0;              ///< sum over levels
  int effective_points = 0;        ///< at the finest level
  int total_points = 0;            ///< at the finest level
  double correspondence_ratio = 0.0;
  /// The refinement finished on its own (stationary point, or the pose stopped
  /// moving) with at least one correspondence - as opposed to running into
  /// max_iterations. Set on the same trajectory as `converged`, so it never
  /// moves a pose. A noisy scan plateaus at its noise floor and never meets the
  /// machine-tight stationary-point epsilons, so `pose_stable && !valid` is the
  /// normal signature of "the optimizer is done, only the strict gate refused
  /// it". It is deliberately *not* part of `valid`: wrong-basin solves plateau
  /// as well (measured, see docs/REVIEW.md 24).
  bool pose_stable = false;
  /// Mean distance from the transformed source points to the closest target
  /// point [m] (PCL's fitness score, computed at voxel-resolution accuracy).
  double fitness_score = 0.0;
  /// Fraction of transformed source points closer than inlier_threshold.
  double inlier_ratio = 0.0;
  double condition_number = std::numeric_limits<double>::infinity();
  int num_degenerate = 0;  ///< eigenvalues <= degeneracy_eigen_ratio * lambda_max
  int num_weak = 0;        ///< eigenvalues <= weak_degeneracy_ratio * lambda_max
  Vector6d degeneracy_eigenvalues = Vector6d::Zero();
  Matrix6d degeneracy_eigenvectors = Matrix6d::Identity();
  double initial_cost = 0.0;  ///< of the best hypothesis, coarse level entry
  double final_cost = 0.0;    ///< mean robust loss at the returned pose
  /// final_cost / (cost at the pose the finest level received). < 1 means the
  /// refinement improved the objective; a value close to 1 with a high cost is
  /// the signature of a failed alignment.
  double cost_ratio = 1.0;
  double elapsed_ms = 0.0;
  PipelineTiming timing;
  std::vector<LevelReport> levels;
  int num_cylinders = 0;     ///< cylinders extracted from the target cloud
  double cylinder_ms = 0.0;  ///< extraction time
  int cylinder_points = 0;   ///< source points registered to a cylinder (finest level)
  int num_source_cylinders = 0;    ///< cylinders extracted from the source cloud
  int cylinder_matches = 0;        ///< source cylinders associated with a target one
  int relative_cylinder_points = 0;  ///< source points that used the radius-ratio residual
  double source_cylinder_ms = 0.0;   ///< source extraction time
  int point_plane_points = 0;  ///< source points that took a k-NN plane (finest level)
  /// Which model each of the finest level's points used in its last
  /// linearisation (zeros unless PipelineConfig::count_correspondences). This is
  /// the diagnostic that answers "how much of the cloud does each term actually
  /// constrain" - see docs/REVIEW.md 28.
  CorrespondenceCounts counts;
  int num_point_planes = 0;    ///< index points with an accepted plane
  double point_plane_ms = 0.0; ///< index build time (thinning + tree)
  int num_hypotheses = 0;    ///< hypotheses scored on the coarse level
  int best_hypothesis = 0;   ///< index of the refined one
  std::vector<double> hypothesis_costs;
};

/// A target cloud prepared once for repeated (scan-to-map) registration.
///
/// Everything that depends on the *target only* is built here: the pyramid of
/// voxel maps, the cylinder models, the k-NN plane index and the index the
/// fitness metrics query. registerToMap() then runs the per-frame half (source
/// sampling, hypotheses, refinement, metrics) against it.
///
/// The handle is immutable once built. registerToMap() is const and may be
/// called concurrently with the same handle (every solver keeps its own state).
/// It is not a self-invalidating cache: if the target cloud or a map-affecting
/// setting changes, build a new handle. `bievr::Registration` does that
/// automatically (see Registration::alignToPreparedTarget()).
class PreparedMap {
 public:
  PreparedMap();
  ~PreparedMap();
  PreparedMap(PreparedMap&&) noexcept;
  PreparedMap& operator=(PreparedMap&&) noexcept;
  PreparedMap(const PreparedMap&) = delete;
  PreparedMap& operator=(const PreparedMap&) = delete;

  /// True when the handle holds a usable map (the target cloud was not empty).
  bool empty() const;
  /// The config that was baked into the maps: preset expanded, level count
  /// clamped to the target extent, voxel/pixel/loss-delta cascade fixed.
  const PipelineConfig& config() const;
  /// Pyramid levels actually built (after the extent clamp).
  int numLevels() const;
  /// Cylinder models the handle carries (0 when it was built with
  /// `use_cylinders = false`, or when the cloud held none). A frame may still
  /// switch them off for itself (Registration::setUseCylinders).
  int numCylinders() const;
  /// One-off cost: map_build_ms, cylinders_ms, point_planes_ms, metrics_ms (the
  /// metric k-NN index). Everything else in PipelineTiming is per-frame.
  const PipelineTiming& buildTiming() const;
  /// Fingerprint of the inputs the maps were built from; see
  /// preparedMapSignature(). Bit-identical inputs => identical maps.
  std::uint64_t signature() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
  friend PipelineResult registerToMap(const PreparedMap&, const Matrix3X&,
                                      const std::vector<double>*, const Isometry3d&, PipelineConfig);
  friend PreparedMap prepareMap(const Matrix3X&, const std::vector<double>*, PipelineConfig);
};

/// Fingerprint of everything a PreparedMap depends on: the target points, the
/// target intensities and the map-affecting settings (voxel/pixel/level
/// cascade, map integrator, cylinder and plane models, metric index). Not the
/// per-frame settings (weights, iterations, source sampling, validation gates).
/// Costs one pass over the target (~2 ms per 100 k points).
std::uint64_t preparedMapSignature(const Matrix3X& target,
                                   const std::vector<double>* target_intensity,
                                   const PipelineConfig& config);

/// Builds the target side of the pipeline. Never throws on an empty target: the
/// returned handle is then empty() and registerToMap() returns the initial
/// guess, exactly like align() does for an empty cloud.
PreparedMap prepareMap(const Matrix3X& target, const std::vector<double>* target_intensity,
                       PipelineConfig config);

/// Registers `source` against a prepared target - the per-frame half of align().
///
/// `config` must describe the same map-affecting settings the handle was built
/// with; if it does not, the geometry falls back to the prepared values (the
/// handle wins, because the maps are already built) and only the per-frame
/// settings are taken from `config`. Results are bit-identical to
/// align(target, target_intensity, source, source_intensity, guess, config).
/// `elapsed_ms` and `timing` cover the per-frame work only; add
/// PreparedMap::buildTiming() for the amortised one-off cost.
PipelineResult registerToMap(const PreparedMap& prepared, const Matrix3X& source,
                             const std::vector<double>* source_intensity,
                             const Isometry3d& initial_guess, PipelineConfig config);

/// Convenience overload.
inline PipelineResult registerToMap(const PreparedMap& prepared, const Matrix3X& source,
                                    const Isometry3d& initial_guess,
                                    const PipelineConfig& config) {
  return registerToMap(prepared, source, nullptr, initial_guess, config);
}

/// Runs the full registration pipeline.
///
/// `target` (3xN) is the reference cloud, `source` (3xM) the cloud to align.
/// `target_intensity` / `source_intensity` are optional, one value per point,
/// negative = unknown. Coordinates must be in metres and the clouds must already
/// be de-distorted. Returns a result even on failure: check `valid`.
///
/// This is exactly `registerToMap(prepareMap(target, target_intensity, config),
/// source, source_intensity, initial_guess, config)`, with the result's timing
/// and `elapsed_ms` covering both halves. Use the two-step form when one target
/// serves several sources (a SLAM submap matched against consecutive scans).
PipelineResult align(const Matrix3X& target, const std::vector<double>* target_intensity,
                     const Matrix3X& source, const std::vector<double>* source_intensity,
                     const Isometry3d& initial_guess, PipelineConfig config);

/// Convenience overload without intensities.
inline PipelineResult align(const Matrix3X& target, const Matrix3X& source,
                            const Isometry3d& initial_guess, const PipelineConfig& config) {
  return align(target, nullptr, source, nullptr, initial_guess, config);
}

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_PIPELINE_H_
