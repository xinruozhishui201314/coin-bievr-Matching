// SPDX-License-Identifier: BSD-3-Clause
//
// Levenberg-Marquardt registration of a point cloud against a BIEVR voxel map.
//
// This is the port of COIN-BIEVR's `coin_bievr::LsqRegistration`
// (ls_optimizer.cpp) to a standalone scan-to-map / scan-to-scan solver. The
// residuals are unchanged:
//
//   geometry  : r_g = p_img.z - I_bump(u, v)                       [m]
//   intensity : r_i = w_I * (I_scan - I_img(u, v))                 [m]
//
// with (u, v) the projection of the point into the voxel's plane-aligned image
// and I_* masked bilinear interpolants of the smoothed images. Both residuals
// share the same 6D Jacobian block, evaluated for the right (body frame)
// perturbation T <- T * Exp(xi).
//
// Additions over the reference implementation, all optional:
//   * eigen-analysis of the normal equations with projection of the update onto
//     the observable subspace (degeneracy handling, no IMU prior needed),
//   * a correspondence distance gate,
//   * a soft prior towards the initial guess,
//   * diagnostics (condition number, effective points, degeneracy axes).

#ifndef PCL_BIEVR_BIEVR_SOLVER_H_
#define PCL_BIEVR_BIEVR_SOLVER_H_

#include <limits>
#include <vector>

#include "pcl_bievr/bievr_common.h"
#include "pcl_bievr/bievr_voxel_map.h"

namespace bievr {

/// Robust loss used for both the residuals and the cost.
enum class LossType {
  /// Geman-McClure: smooth and *saturating*. Every residual costs at most
  /// 0.5 * delta^2, and an unmatched point is charged exactly that, so the
  /// objective does not jump when a correspondence appears or disappears. This
  /// is what makes a plain multi-start / coarse-to-fine solve stable without a
  /// motion prior (default).
  kGemanMcClure = 0,
  /// Huber, matching COIN-BIEVR. Only the matched residuals are summed, so the
  /// objective changes when correspondences change; kept for compatibility and
  /// for comparisons.
  kHuber = 1
};

struct SolverConfig {
  LossType loss = LossType::kGemanMcClure;
  int max_iterations = 30;      ///< outer iterations
  int lm_max_iterations = 20;   ///< LM damping retries per iteration
  double huber_delta = 0.1;     ///< geometric robust threshold [m]
  double huber_delta_intensity = 0.1;
  bool use_intensity = true;
  /// Scales the raw intensity difference into metres. COIN-BIEVR uses 0.0015 for
  /// intensities normalised to [0, 255]; keep that convention.
  double intensity_weight = 0.0015;
  /// Reject correspondences whose point-to-plane residual exceeds this [m].
  /// <= 0 disables the gate (the robust weight already bounds the influence).
  double max_correspondence_distance = 0.0;
  /// When a source point finds no usable pixel in any map of the cascade, fall
  /// back to the *plane* of the finest planar patch that contains it: residual
  /// n^T (p - c) with the patch normal and centroid (no height image involved, so
  /// the curvature bias of a coarse image is not introduced). The weight is the
  /// square root of this factor times the robust weight; 0 disables the term.
  /// This is what keeps the ~90 % of points that a sparse scan leaves without a
  /// resolved pixel inside the problem, which is the main accuracy/robustness
  /// lever against point-to-point/point-to-plane ICP and GICP.
  double plane_fallback_weight = 0.0;
  /// Only use intensity residuals for points closer than this to the source
  /// sensor origin [m]; <= 0 disables the limit (COIN-BIEVR uses 15 m for Ouster).
  double intensity_max_range = 0.0;

  double rotation_epsilon = 1e-7;      ///< [rad]
  double translation_epsilon = 1e-7;   ///< [m]
  double cost_epsilon = 1e-10;         ///< relative cost improvement to stop

  /// Project the LM update onto the well conditioned subspace of H. Directions
  /// whose *scaled* eigenvalue is below `degeneracy_eigen_ratio * lambda_max` are
  /// frozen, which is what keeps a scan-to-scan solve from drifting along
  /// unobservable directions (e.g. yaw over an open field) without any IMU prior.
  ///
  /// "Scaled" means the eigen-analysis is done on
  ///   H_s = S H S,  S = diag(1/L, 1/L, 1/L, 1, 1, 1),
  /// with L the mean range of the source cloud. The rotational Jacobian is
  /// proportional to the distance of a point from the sensor, so dividing the
  /// rotation block by L puts rotations [rad * L = m] and translations [m] into
  /// the same unit and makes their eigenvalues comparable. (Normalising by
  /// diag(H), as a correlation matrix would, destroys exactly the information
  /// that identifies a *weakly* constrained direction, so it is not used.)
  /// The reported eigenvalues are additionally divided by the largest one, so
  /// they are dimensionless ratios in (0, 1].
  bool use_degeneracy_projection = true;
  double degeneracy_eigen_ratio = 1e-4;
  /// Report directions below this scaled eigenvalue fraction as "weak" too (the
  /// solver still uses them). Only used for diagnostics.
  double weak_eigen_ratio = 1e-2;
  /// Soft prior towards the initial guess (0 disables). Units: information per
  /// (m^2) and per (rad^2).
  double prior_translation_weight = 0.0;
  double prior_rotation_weight = 0.0;

  /// Upper bound on the number of source points used by the solver (safety net).
  int64_t max_source_points = 200000;
  /// Minimum fraction of source points that must find a correspondence for the
  /// result to be reported as valid.
  double min_correspondence_ratio = 0.1;
  /// Minimum absolute number of correspondences for a valid result.
  int min_correspondence_count = 20;
};

/// Diagnostics produced by Solver::align().
struct SolverResult {
  bool converged = false;
  bool valid = false;  ///< converged AND enough correspondences
  int iterations = 0;
  int effective_points = 0;      ///< points with a geometric correspondence
  int intensity_points = 0;      ///< points that also had a photometric residual
  int total_points = 0;
  double correspondence_ratio = 0.0;
  double initial_cost = 0.0;
  double final_cost = 0.0;
  double condition_number = std::numeric_limits<double>::infinity();
  /// Ascending eigenvalues of the final normal equations, and the corresponding
  /// directions in the tangent space at the final pose. The first
  /// `num_degenerate` columns are the unobservable directions.
  Vector6d degeneracy_eigenvalues = Vector6d::Zero();
  Matrix6d degeneracy_eigenvectors = Matrix6d::Identity();
  int num_degenerate = 0;
  /// Directions below `weak_eigen_ratio` (scaled, relative eigenvalue) - a
  /// superset of the degenerate ones, useful to detect *weakly* constrained
  /// geometry.
  int num_weak = 0;
  Matrix6d H = Matrix6d::Zero();
};

class Solver {
 public:
  /// `source` is a 3xN matrix of points in the source frame. `source_intensities`
  /// (optional) must be one value per point, negative = unknown. The map and the
  /// point matrix must outlive the solver.
  Solver(const VoxelMap& map, const Matrix3X& source,
         const std::vector<double>* source_intensities, const SolverConfig& config);

  /// Multi-scale correspondence cascade: `maps` must be ordered from the finest
  /// to the coarsest voxel size. For every source point the first map that
  /// yields a *usable* patch (planar voxel, valid pixel, residual inside the
  /// gate) provides the correspondence. This is the multi-resolution map idea:
  /// fine patches give the accurate but sparse residuals where the data is
  /// dense, coarse patches keep the point in the problem where it is not (e.g. a
  /// single-scan target), so both the accuracy *and* the correspondence ratio
  /// improve at no extra map-building cost when the pyramid levels are reused.
  /// All maps must be expressed in the same frame (the target frame).
  Solver(const std::vector<const VoxelMap*>& maps, const Matrix3X& source,
         const std::vector<double>* source_intensities, const SolverConfig& config);

  /// Same, plus a list of coarser maps used only for the photometric residual
  /// (see `intensity_maps_`). `intensity_maps` may be empty.
  Solver(const std::vector<const VoxelMap*>& maps,
         const std::vector<const VoxelMap*>& intensity_maps, const Matrix3X& source,
         const std::vector<double>* source_intensities, const SolverConfig& config);

  /// Runs the optimisation. `T` is the initial guess on input and the estimate on
  /// output. Returns result().valid.
  bool align(Isometry3d& T);

  /// Mean robust loss over all source points at pose `T` (matched points
  /// contribute their loss, unmatched points the saturation value). No state is
  /// modified; used for hypothesis ranking and by the unit tests.
  double evaluateCost(const Isometry3d& T) const;

  /// Normal equations of the robust cost at pose `T` (no state change). Exposed
  /// for the Jacobian unit tests and for degeneracy analysis on a given pose.
  void linearizeAt(const Isometry3d& T, Matrix6d& H, Vector6d& b, int* effective = nullptr,
                   int* intensity = nullptr) const;

  const SolverResult& result() const { return result_; }
  const SolverConfig& config() const { return config_; }

 private:
  struct Stats {
    int effective = 0;
    int intensity = 0;
    int unmatched = 0;
  };

  /// Accumulates the normal equations / cost at pose T. H and b may be nullptr.
  /// The cost is the mean per-point loss (see LossType).
  double linearize(const Isometry3d& T, Matrix6d* H, Vector6d* b, Stats* stats,
                   bool penalize_unmatched) const;
  double lossValue(double r, double delta) const;
  double lossWeight(double r, double delta) const;
  double lossSaturation(double delta) const;
  void solveDamped(const Matrix6d& H, const Vector6d& b, double lambda, Vector6d& delta) const;
  bool isConverged(const Vector6d& delta, double relative_cost_change) const;
  void analyzeDegeneracy(const Matrix6d& H);

  const std::vector<const VoxelMap*> maps_;  ///< finest -> coarsest
  /// Optional coarser maps used *only* for the photometric residual. The
  /// geometric residual needs the finest patch (a coarse height image is a
  /// biased surrogate of the surface), but the photometric residual needs a
  /// patch whose intensity image still resolves texture: a window grid of 2.4 m
  /// is invisible inside a 0.25 m patch (its intensity image is flat, so the
  /// photometric Jacobian vanishes), while a 1.0 m patch has 10 cm pixels and
  /// sees the grid. Decoupling the two scales is what makes facades informative
  /// along their own plane.
  const std::vector<const VoxelMap*> intensity_maps_;
  const Matrix3X* source_ = nullptr;
  const std::vector<double>* intensities_ = nullptr;
  Matrix3X source_buffer_;            ///< storage only used when subsampling
  std::vector<double> intensity_buffer_;
  SolverConfig config_;
  bool use_intensity_ = false;
  std::vector<Matrix3d> skew_source_;
  std::vector<double> source_ranges_;
  double characteristic_length_ = 1.0;  ///< mean range L, see SolverConfig
  SolverResult result_;
  Isometry3d T_prior_ = Isometry3d::Identity();
  double lambda_ = -1.0;
};

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_SOLVER_H_
