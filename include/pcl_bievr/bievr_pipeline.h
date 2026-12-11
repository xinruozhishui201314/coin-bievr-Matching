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
  /// Voxel edge at the finest level [m]. 0.5 m is BEVIR/COIN-BIEVR's value and is
  /// what the validation sweeps confirm for scan-to-scan and scan-to-submap.
  double voxel_size = 0.5;
  /// Image pixel edge at the finest level [m]. COIN-BIEVR uses voxel_size / 10.
  double pixel_size = 0.05;
  /// Number of pyramid levels. 3 (voxels 2.0 / 1.0 / 0.5 m by default) is what
  /// the robustness sweeps in docs/REVIEW.md confirm; 1 = single resolution.
  int num_levels = 3;
  /// Coarse voxel = voxel_size * level_scale^level (pixel size keeps the ratio).
  double level_scale = 2.0;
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
  int64_t max_source_points = 30000;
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

  // ------------------------------------------------------------------ estimation
  LossType loss = LossType::kGemanMcClure;
  /// Robust threshold at the finest level [m]. Coarse levels scale it with the
  /// voxel size (a 1 m voxel cannot resolve 5 cm), see loss_delta_scale.
  double loss_delta = 0.1;
  /// loss_delta(level) = loss_delta * (voxel(level) / voxel_size)^loss_delta_scale.
  double loss_delta_scale = 1.0;
  int max_iterations = 30;
  /// Hard point-to-plane gate [m]; <= 0 disables it.
  double max_correspondence_distance = 0.0;
  bool use_degeneracy_projection = true;
  double degeneracy_eigen_ratio = 1e-4;

  // -------------------------------------------------------- initial guess search
  /// Score a set of hypotheses around the initial guess on the coarsest level.
  /// Enable this for loop-closure matching without a prior.
  bool search_initial_guess = false;
  /// Half width of the (xyz) translation search box [m]; 0 disables that axis.
  double search_translation = 0.0;
  /// Half width of the yaw search [deg].
  double search_yaw_deg = 0.0;
  /// Number of samples per translation axis (odd; 1 = centre only).
  int search_translation_steps = 1;
  /// Number of yaw samples (1 = centre only).
  int search_yaw_steps = 1;
  /// How many of the best hypotheses are refined through the full pyramid.
  int max_hypotheses = 1;
  /// Iterations allowed while scoring a hypothesis.
  int search_iterations = 8;

  // ------------------------------------------------------------------ validation
  double min_correspondence_ratio = 0.1;
  int min_correspondence_count = 20;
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
  double elapsed_ms = 0.0;
  std::vector<LevelReport> levels;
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
