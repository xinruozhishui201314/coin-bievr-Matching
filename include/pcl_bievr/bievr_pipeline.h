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
#include <vector>

#include "pcl_bievr/bievr_common.h"
#include "pcl_bievr/bievr_cylinder.h"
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
};

struct PipelineConfig {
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
  double line_weight = 0.0;
  /// Weight of the blob (point-to-centroid) part of the unstructured fallback.
  /// Biased by half a voxel, off by default; see SolverConfig::blob_weight.
  double blob_weight = 0.0;
  /// Weight of the in-plane axis of a 1-D voxel (see SolverConfig::line_perp_weight).
  double line_perp_weight = 0.0;
  // ------------------------------------------------------------------- cylinders
  /// Extract pole/trunk/pipe cylinders from the target cloud and register the
  /// source points against them (see bievr_cylinder.h and SolverConfig's
  /// cylinder_weight). A plane patch taken from a pole strip is offset from the
  /// true surface by roughly the radius, so a cylinder is both a *better*
  /// residual (unbiased, surface-aligned) and a constraint in a direction
  /// (radial) that a strip's patch cannot express. Off on sparse/small clouds
  /// where no cylinder reaches the extraction gates.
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
  /// Extraction parameters. `voxel_size` is derived from `voxel_size` unless set.
  CylinderConfig cylinder;
  /// Extraction is skipped entirely on clouds below this size.
  int64_t min_cylinder_points = 1000;
  /// Levels coarser than this are dropped (the finest level is always kept).
  /// 0 = derive it from the target extent: ratio * bbox diagonal. A 4 m voxel
  /// only makes sense if the scene is much larger than 4 m.
  double coarsest_voxel_limit = 0.0;
  double coarsest_voxel_extent_ratio = 0.125;

  int min_points_per_voxel = 4;
  bool use_planarity_check = true;
  double planarity_threshold = 0.15;
  double min_inplane_ratio = 0.02;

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

struct PipelineResult {
  Isometry3d T = Isometry3d::Identity();
  bool converged = false;  ///< the finest level reached a stationary point
  bool valid = false;      ///< converged AND enough correspondences
  bool intensity_used = false;
  int iterations = 0;              ///< sum over levels
  int effective_points = 0;        ///< at the finest level
  int total_points = 0;            ///< at the finest level
  double correspondence_ratio = 0.0;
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
  std::vector<LevelReport> levels;
  int num_cylinders = 0;     ///< cylinders extracted from the target cloud
  double cylinder_ms = 0.0;  ///< extraction time
  int cylinder_points = 0;   ///< source points registered to a cylinder (finest level)
  int num_hypotheses = 0;    ///< hypotheses scored on the coarse level
  int best_hypothesis = 0;   ///< index of the refined one
  std::vector<double> hypothesis_costs;
};

/// Runs the full registration pipeline.
///
/// `target` (3xN) is the reference cloud, `source` (3xM) the cloud to align.
/// `target_intensity` / `source_intensity` are optional, one value per point,
/// negative = unknown. Coordinates must be in metres and the clouds must already
/// be de-distorted. Returns a result even on failure: check `valid`.
PipelineResult align(const Matrix3X& target, const std::vector<double>* target_intensity,
                     const Matrix3X& source, const std::vector<double>* source_intensity,
                     const Isometry3d& initial_guess, const PipelineConfig& config);

/// Convenience overload without intensities.
inline PipelineResult align(const Matrix3X& target, const Matrix3X& source,
                            const Isometry3d& initial_guess, const PipelineConfig& config) {
  return align(target, nullptr, source, nullptr, initial_guess, config);
}

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_PIPELINE_H_
