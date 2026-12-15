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
#include <memory>
#include <vector>

#include "pcl_bievr/bievr_common.h"
#include <unordered_map>

#include "pcl_bievr/bievr_cylinder.h"
#include "pcl_bievr/bievr_point_plane.h"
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
  /// LM damping retries per iteration. Every retry costs one linearisation of the
  /// whole cloud, so a long chain is expensive. Measured: with the factor-of-four
  /// damping update, eight retries cover a wider trust-region range than the old
  /// twenty doublings and cost ~1.5x less wall clock (the old default of 20 with
  /// doublings produced 3.6 rejected trials per accepted one - 78 % of the
  /// solver's linearisations spent on steps that were thrown away).
  int lm_max_iterations = 8;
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
  /// Diagnostic switch: count which branch of the cascade each point took (see
  /// CorrespondenceCounts). Off by default - it is bookkeeping inside the point
  /// loop and the hot path pays for nothing it does not use. It never changes a
  /// pose, a cost or any existing diagnostic.
  bool count_correspondences = false;
  /// This is what keeps the ~90 % of points that a sparse scan leaves without a
  /// resolved pixel inside the problem, which is the main accuracy/robustness
  /// lever against point-to-point/point-to-plane ICP and GICP.
  double plane_fallback_weight = 0.0;
  /// Weight of the *unstructured* fallback, i.e. the residual used where no
  /// planar patch exists at all (grass, foliage, trunks, poles, rubble - the
  /// scene types where a point-to-plane model has nothing to fit). Two cases,
  /// both decided from the PCA of the points inside the target voxel:
  ///
  ///   * 1-D voxel (`sqrt(lambda1) < line_spread_ratio * voxel_size`): the
  ///     points lie along a line, e.g. a trunk/pole crossing the voxel, or a
  ///     single scan ring on a curved surface. The line *position* is well
  ///     determined, so the two residuals perpendicular to it (`e0`, `e1`) are
  ///     point-to-line distances: exact, unbiased, and they add exactly the
  ///     constraint a pole gives (2 of 3 translations).
  ///   * anything else (a "blob", e.g. a crown or a grass tuft): only
  ///     point-to-centroid residuals are available, which are quantised to half
  ///     a voxel and therefore *biased*; they are added with
  ///     `blob_weight` (0 = off by default) and only along the voxel's principal
  ///     axes, which is GICP's whitening without the k-NN search.
  ///
  /// Both are only reached when the height image *and* the planar fallback
  /// failed, so they never perturb a well-conditioned scene. 0 disables the
  /// whole term.
  double line_weight = 0.0;
  double blob_weight = 0.0;
  /// A voxel is treated as 1-D when the in-plane spread is below this fraction
  /// of the voxel edge (`sqrt(lambda1) < ratio * voxel_size`).
  double line_spread_ratio = 0.35;
  /// Weight of the *second* (in-plane) axis of a 1-D voxel. A single scan ring
  /// crossing a ground voxel is 1-D: its minimum-variance axis is the surface
  /// normal (a valid point-to-plane constraint) but its in-plane perpendicular is
  /// a *tangential* direction of the surface, and constraining that forbids
  /// sliding along the ground - which is what turned the open field into a 3.6 m
  /// error. Kept separate and 0 by default: only the well-determined axis is used.
  double line_perp_weight = 0.0;
  /// Weight of the **point-to-cylinder** residual (see bievr_cylinder.h). A source
  /// point that lies on the surface of a validated cylinder (pole, trunk, pipe)
  /// uses `||(I - a a^T)(p - c)|| - r` instead of the patch residual, because the
  /// patch plane of a pole strip is offset from the real axis by ~the radius,
  /// while the cylinder axis is estimated from the whole pole. The residual
  /// constrains the two translations perpendicular to the axis, i.e. exactly the
  /// information the plane model cannot see. 0 disables the term (the solver's
  /// default: the pipeline enables it and injects the models via setCylinders, so
  /// a bare Solver behaves exactly as before). A weight below 1 (the pipeline uses
  /// 0.5) compensates for the ~5 % radius shrink that the extraction inherits from
  /// observing a pole from one side with range noise.
  double cylinder_weight = 0.0;
  /// Weight of the **per-point (k-NN) plane** residual (see
  /// bievr_point_plane.h). Used for the points for which the patch cascade
  /// produces nothing - the coarse fallback that a sparse scan lives on. The
  /// k-NN plane is fitted to the actual neighbouring *points* of the target
  /// around the correspondence instead of to the voxel's own points, which is
  /// the model GICP uses and the reason its single-scan accuracy is better.
  /// 0 disables it (the solver default; the pipeline turns it on).
  double point_plane_weight = 0.0;
  /// true: the k-NN plane is tried before the voxel plane fallback
  /// (plane_fallback_weight). false: only where the voxel plane is unusable.
  bool point_plane_prefer = true;
  /// Re-query the target neighbourhood once the source point has moved this far
  /// from where its plane was cached [m]. The plane itself stays valid while the
  /// point stays inside the neighbourhood, so this is a cache refresh, not a
  /// correspondence radius.
  double point_plane_refresh = 0.2;

  /// Measure the cylinder residual against the *ratio* of the two fitted radii
  /// instead of the target radius alone:
  ///
  ///   r = rho_t(T p) - (r_t / r_s) * rho_s(p)
  ///
  /// where rho_s is the point's own distance to its *source* cylinder. The
  /// extraction's radius bias is a systematic shrink of the fitted circle
  /// (REVIEW 10.4: -5.4 mm on a 12-20 cm pole, reproduced by Gauss-Newton from
  /// ground truth), so two fits of the same pole are small by a similar
  /// *relative* amount and the ratio cancels it, while the absolute form
  /// (rho_t - r_t) bakes the bias into the pose. Needs the source cylinders and
  /// their 3D-3D association (setSourceCylinders); a point without one keeps the
  /// absolute residual, so this can only change what it can improve.
  bool cylinder_relative = true;
  /// |radial distance - radius| gate of the cylinder residual [m].
  double cylinder_gate = 0.15;
  /// Give the cylinder residual priority over the patch correspondence (a pole
  /// strip is *planar*, so without priority the biased patch would win), instead
  /// of using it only where no patch exists.
  bool cylinder_first = true;
  /// Minimum number of target points a voxel needs before its PCA is trusted for
  /// the unstructured fallback (the map's own `min_points_per_voxel`).
  int structure_min_points = 4;
  /// Reject an unstructured residual larger than `structure_gate_fraction` voxel
  /// edges [fraction of voxel_size]. A 1-D voxel's line is fitted to the points
  /// *inside that voxel*, so a residual beyond half an edge means the point does
  /// not belong to that line any more - it belongs to the neighbouring voxel's
  /// model, or the "line" is not a line. The same argument bounds the blob form
  /// (point-to-centroid is quantised to half an edge, so anything larger is pure
  /// bias). 0.25 (a quarter edge) is the default because it measured best over
  /// the 96-case battery: median 1.757 mm against 1.908 mm for the term off and
  /// 1.916 mm for a half-edge gate, with the same valid count (88/96 vs 86/96) and
  /// the worst park/5 case 13.33 -> 4.21 mm. <= 0 disables the gate.
  double structure_gate_fraction = 0.25;
  /// Only use the unstructured fallback on maps whose voxel is at most this large
  /// [m]; <= 0 means "any size". This matters: at a 1-2 m coarse voxel a flat
  /// open field is full of thin slivers that *look* 1-D, and their centroid-based
  /// residuals are biased by up to half the voxel, which is what turned a
  /// 172 mm open-field error into 3.6 m in the first measurement. The pipeline
  /// therefore enables the term only on the finest level.
  double structure_max_voxel = 0.0;
  /// Only use intensity residuals for points closer than this to the source
  /// sensor origin [m]; <= 0 disables the limit (COIN-BIEVR uses 15 m for Ouster).
  double intensity_max_range = 0.0;

  double rotation_epsilon = 1e-7;      ///< [rad]
  double translation_epsilon = 1e-7;   ///< [m]
  /// Step below which the pose counts as *plateaued* [rad] / [m]. The epsilons
  /// above are machine-tight on purpose: they must not stop a degenerate scene
  /// that is still creeping along its unobservable direction (a corridor keeps
  /// improving at ~1e-4 per iteration, and stopping it early cost 0.9 m of
  /// accuracy - measured). A noisy scan, in contrast, plateaus with steps of
  /// 1e-8 rad and then runs into max_iterations with converged=false, which used
  /// to report a *correct* 10.8 mm solve as invalid. These looser thresholds only
  /// decide that flag: they never stop an iteration, so no pose moves.
  double plateau_rotation_epsilon = 1e-4;
  double plateau_translation_epsilon = 1e-4;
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

  /// Threads used to linearise over the source cloud (0 = all hardware threads).
  /// The loop is cut into a *fixed* number of chunks, so the result is identical
  /// for any thread count - only the wall clock changes. Set 1 for
  /// single-threaded, reproducible timing runs.
  int max_threads = 0;

  /// Upper bound on the number of source points used by the solver (safety net).
  int64_t max_source_points = 200000;
  /// Minimum fraction of source points that must find a correspondence for the
  /// result to be reported as valid.
  double min_correspondence_ratio = 0.1;
  /// Minimum absolute number of correspondences for a valid result.
  int min_correspondence_count = 20;
};

/// Diagnostics produced by Solver::align().
/// How the points of one linearisation were turned into residuals, i.e. which
/// model won the correspondence cascade (docs/REVIEW.md 28). Opt-in because it is
/// bookkeeping in the inner loop: the counters are only incremented when
/// `SolverConfig::count_correspondences` is set, and they never touch the math.
struct CorrespondenceCounts {
  int64_t surface = 0;         ///< COIN-BIEVR's own residual: a height-image pixel
  int64_t plane_fallback = 0;  ///< voxel plane, no usable pixel: n^T (p - c)
  int64_t knn_plane = 0;       ///< per-point k-NN plane
  int64_t cylinder = 0;        ///< point-to-cylinder
  int64_t line = 0;            ///< 1-D voxel: point-to-line (the unbiased
                               ///< "point-to-point" of an unstructured voxel)
  int64_t blob = 0;            ///< blob voxel: point-to-centroid (biased)
  int64_t unmatched = 0;       ///< no correspondence at all: the point is dropped
  /// Sum of |residual| over the three geometric branches, for a mean-residual
  /// comparison between them (a biased anchor shows up as a large mean).
  double abs_surface = 0.0;
  double abs_plane_fallback = 0.0;
  double abs_knn_plane = 0.0;
  int64_t total() const {
    return surface + plane_fallback + knn_plane + cylinder + line + blob + unmatched;
  }
  void add(const CorrespondenceCounts& o) {
    surface += o.surface;
    plane_fallback += o.plane_fallback;
    knn_plane += o.knn_plane;
    cylinder += o.cylinder;
    line += o.line;
    blob += o.blob;
    unmatched += o.unmatched;
    abs_surface += o.abs_surface;
    abs_plane_fallback += o.abs_plane_fallback;
    abs_knn_plane += o.abs_knn_plane;
  }
};

struct SolverResult {
  bool converged = false;
  bool valid = false;  ///< converged AND enough correspondences
  /// True when the pose stopped moving (last accepted step below
  /// plateau_*_epsilon) or the loop hit a stationary point, and at least one
  /// correspondence contributed. Set on the *same* trajectory as `converged`, so
  /// it never changes a pose. A noisy scan plateaus at its noise floor and never
  /// reaches the machine-tight stationary-point epsilons, so this is what
  /// distinguishes "the refinement finished" from "it ran into max_iterations".
  /// It is deliberately *not* what `SolverResult::valid` is computed from: a
  /// wrong-basin solve plateaus too (measured, docs/REVIEW.md 24).
  bool pose_stable = false;
  int iterations = 0;
  int effective_points = 0;      ///< points with a geometric correspondence
  int point_plane_points = 0;    ///< of which took the per-point (k-NN) plane
  int relative_cylinder_points = 0;  ///< of which used the source->target radius ratio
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
  /// Correspondence-type histogram of the last linearisation (all zeros unless
  /// SolverConfig::count_correspondences was set).
  CorrespondenceCounts counts;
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

  /// Cylinders of the target (see bievr_cylinder.h). The pointer must stay valid
  /// for the lifetime of the solver; a null pointer or an empty list disables the
  /// point-to-cylinder residual.
  void setCylinders(const std::vector<Cylinder>* cylinders);

  /// Source-frame cylinders + their per-point binding + the 3D-3D association to
  /// the target cylinders (see bindSourceCylinders). The binding is built by the
  /// pipeline for *this* source array, so `binding->cylinder_of_point` must have
  /// one entry per source point. Passing nullptr restores the absolute residual.
  void setSourceCylinders(const std::vector<Cylinder>* source_cylinders,
                          const SourceCylinderBinding* binding) {
    source_cylinders_ = source_cylinders;
    source_binding_ = binding;
  }

  /// Per-point (k-NN) plane model of the target (see bievr_point_plane.h). The
  /// pointer must stay valid for the lifetime of the solver; a null pointer
  /// disables the term.
  void setPointPlanes(const PointPlaneIndex* indices) {
    point_planes_ = indices;
    point_plane_cached_.assign(0, 0);
  }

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
    int point_plane = 0;
    int relative_cylinder = 0;
    int intensity = 0;
    int unmatched = 0;
    CorrespondenceCounts counts;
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
  const std::vector<Cylinder>* cylinders_ = nullptr;
  const std::vector<Cylinder>* source_cylinders_ = nullptr;
  const SourceCylinderBinding* source_binding_ = nullptr;
  const PointPlaneIndex* point_planes_ = nullptr;
  /// One recorded contribution of a source point: the scaled Jacobian row, the
  /// loss-weighted copy of it and the scaled residual. Round 19 splits the point
  /// loop into a phase that *evaluates* points (order-free once the 6x6 update is
  /// deferred) and a phase that *reduces* the records in point order, which is
  /// what keeps H and b bit-identical while the evaluation becomes free to be
  /// rearranged or vectorised.
  struct Contribution {
    Row6d J = Row6d::Zero();
    Row6d wJ = Row6d::Zero();
    double r = 0.0;
  };

  /// Per-chunk scratch for the recorded contributions, one vector per chunk. Kept
  /// on the solver (not in Accum, which is rebuilt every pass) so the capacities
  /// survive the hundreds of linearisations a frame performs.
  mutable std::vector<std::vector<Contribution>> contrib_buffers_;

  /// Persistent worker pool for the chunked point loop. Created on first use and
  /// sized to `linearize`'s thread count: a Gauss-Newton pass is a ~1 ms job that
  /// used to create and join its threads every time (3.1 % of the linearisation
  /// time at the realtime preset, measured). `mutable` because linearize() is const
  /// and the pool is a cache of threads, not of results.
  mutable std::unique_ptr<ChunkPool> pool_;
  mutable int pool_threads_ = 0;

  /// Per-source-point cache of the matched k-NN plane. `mutable` because
  /// linearize() is const but the cache is an implementation detail.
  mutable std::vector<uint8_t> point_plane_cached_;
  mutable std::vector<Vector3d> point_plane_centroid_;
  mutable std::vector<Vector3d> point_plane_normal_;
  mutable std::vector<Vector3d> point_plane_anchor_;
  /// Spatial hash of the cylinders (cell -> cylinder indices), built by
  /// setCylinders. Iterating a 40-pole list per source point per iteration was
  /// ~20 % of the runtime; the hash makes it negligible.
  struct CylinderCell {
    int64_t x = 0, y = 0, z = 0;
    bool operator==(const CylinderCell& o) const { return x == o.x && y == o.y && z == o.z; }
  };
  struct CylinderCellHash {
    size_t operator()(const CylinderCell& c) const;
  };
  std::unordered_map<CylinderCell, std::vector<int>, CylinderCellHash> cylinder_grid_;
  void buildDenseCylinderGrid();
  bool cylinderCandidates(const Vector3d& p, const int32_t** begin, const int32_t** end) const;
  /// Dense CSR mirror of `cylinder_grid_` (same cells, same per-cell order).
  /// Measured: 99.3 % of the cylinder probes land in an empty cell, so the probe
  /// was a hash lookup that almost always missed - 13 % of the linearisation
  /// loop. A flat index answers the miss case in a few cycles and yields the
  /// *identical* per-cell candidate list, so the residuals are bit-for-bit
  /// unchanged. Built only when the bounding box is small enough; otherwise the
  /// hash map is used as before.
  struct CylinderDense {
    int64_t nx = 0, ny = 0, nz = 0;
    int64_t x0 = 0, y0 = 0, z0 = 0;
    std::vector<int32_t> start;  ///< nx*ny*nz + 1 offsets into `items`
    std::vector<int32_t> items;  ///< cylinder indices, insertion order per cell
    bool usable() const { return !items.empty(); }
  };
  CylinderDense cylinder_dense_;
  /// The cylinder list the grid was built for, and the gate it used: the pipeline
  /// attaches the same list to every solver it builds (one per level, per
  /// hypothesis, the polish and its guard), and rebuilding a hash of a few
  /// hundred poles plus its dense mirror each time is pure waste when neither
  /// the list nor the gate changed. Both are part of the identity, so a stale
  /// grid can never be used.
  const std::vector<Cylinder>* cylinder_grid_source_ = nullptr;
  double cylinder_grid_gate_ = -1.0;
  double cylinder_cell_ = 0.5;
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
