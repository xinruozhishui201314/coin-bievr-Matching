// SPDX-License-Identifier: BSD-3-Clause
//
// PCL-style registration front end *without* a PCL dependency.
//
// The API mirrors `pcl::Registration`
//   setInputSource() / setInputTarget() / align() / getFinalTransformation()
// so that code written against the PCL adapter (`pcl::BIEVRRegistration`, see
// pcl/bievr_registration.h) can also be built without PCL, e.g. inside a
// ROS-independent back end or a unit test. `pcl::BIEVRRegistration` is a thin
// wrapper around this class.
//
// Example (loop-closure matching of a query keyframe against a submap):
// \code
//   bievr::Registration reg;
//   reg.setInputTarget(submap_points, &submap_intensities);
//   reg.setInputSource(query_points, &query_intensities);
//   reg.setInputVoxelSize(0.5);
//   reg.setUseIntensity(true);              // needs intensity on both clouds
//   reg.setSearchInitialGuess(true, 8.0, 30.0);   // unknown yaw/offset
//   if (reg.align(prior) && reg.isAlignmentValid()) {
//     Eigen::Isometry3d T_target_source = reg.getFinalTransformation();
//     double ratio = reg.getCorrespondenceRatio();
//     int weak = reg.getNumWeakDirections();      // 0..6, reject if large
//   }
// \endcode

#ifndef PCL_BIEVR_BIEVR_API_H_
#define PCL_BIEVR_BIEVR_API_H_

#include <cstdint>
#include <vector>

#include "pcl_bievr/bievr_common.h"
#include "pcl_bievr/bievr_pipeline.h"

namespace bievr {

class Registration {
 public:
  Registration() = default;

  // ------------------------------------------------------------------- inputs
  /// Target (reference) cloud, 3xN in metres. The data is *not* copied, it must
  /// stay alive until align() returns. `intensity` (optional) must have one
  /// entry per point, negative = unknown; passing nullptr disables the
  /// photometric term (even if setUseIntensity(true)).
  void setInputTarget(const Matrix3X& target, const std::vector<double>* intensity = nullptr) {
    target_ = &target;
    target_intensity_ = intensity;
  }
  void setInputTarget(const Matrix3X& target, const std::vector<double>& intensity) {
    setInputTarget(target, &intensity);
  }
  /// Source (query) cloud, 3xM, expressed in the source sensor frame.
  void setInputSource(const Matrix3X& source, const std::vector<double>* intensity = nullptr) {
    source_ = &source;
    source_intensity_ = intensity;
  }
  void setInputSource(const Matrix3X& source, const std::vector<double>& intensity) {
    setInputSource(source, &intensity);
  }

  // ---------------------------------------------------------------- config
  /// Voxel edge of the finest pyramid level [m] (default 0.5).
  void setInputVoxelSize(double voxel_size) {
    config_.voxel_size = voxel_size;
    config_.pixel_size = 0.1 * voxel_size;
  }
  /// Image pixel edge of the finest level [m] (default voxel_size / 10).
  void setPixelSize(double pixel) { config_.pixel_size = pixel; }
  void setNumLevels(int levels) { config_.num_levels = levels; }
  void setLevelScale(double scale) { config_.level_scale = scale; }
  void setUsePlanarityCheck(bool on) { config_.use_planarity_check = on; }
  void setMinInplaneRatio(double ratio) { config_.min_inplane_ratio = ratio; }
  void setMaxSourcePoints(int64_t n) { config_.max_source_points = n; }
  void setUseIntensity(bool on) { config_.use_intensity = on; }
  void setIntensityWeight(double weight) { config_.intensity_weight = weight; }
  void setNormalizeIntensity(bool on) { config_.normalize_intensity = on; }
  void setIntensityMaxRange(double range) { config_.intensity_max_range = range; }
  void setIntensityMaxLevel(int level) { config_.intensity_max_level = level; }
  void setLossType(LossType loss) { config_.loss = loss; }
  void setLossDelta(double delta) { config_.loss_delta = delta; }
  void setMaxIterations(int iterations) { config_.max_iterations = iterations; }
  void setMaxCorrespondenceDistance(double distance) {
    config_.max_correspondence_distance = distance;
  }
  void setDegeneracyProjection(bool on) { config_.use_degeneracy_projection = on; }
  void setDegeneracyEigenRatio(double ratio) { config_.degeneracy_eigen_ratio = ratio; }
  void setWeakEigenRatio(double ratio) { config_.weak_degeneracy_ratio = ratio; }
  void setMinCorrespondenceRatio(double ratio) { config_.min_correspondence_ratio = ratio; }
  void setComputeFitnessMetrics(bool on) { config_.compute_fitness_metrics = on; }

  /// Point-to-cylinder model (poles, trunks, pipes, pipe racks): ON by default.
  ///
  /// Turning it off leaves the COIN-BIEVR correspondences alone - the voxel
  /// height/intensity images, the voxel-plane fallback and (optionally, see
  /// setUsePointPlanes) the per-point k-NN plane. The switch works on *both*
  /// halves: with it off, prepareMap() does not extract target cylinders (a
  /// build-side saving even for a cloud that has none, because the extraction
  /// still scans it) and align() neither extracts source cylinders nor gives
  /// the model to any solver. On a handle that was built *with* the models the
  /// switch is still honoured per frame, so one map can serve both settings.
  ///
  /// Measured on the analytic scenes (docs/REVIEW.md 27, 2 cores): per frame
  /// -12 % ... -25 % on clouds that contain poles/pipes, 0 % on a cloud that has
  /// none; map build -5 % ... -25 %. Accuracy: unchanged to +0.5 mm on scenes
  /// where cylinders are a small part of the geometry, but +1.2 ... +2.7 mm on
  /// the pole-dominated park (3.8 -> 6.5 mm at 5 target scans), because a pole
  /// strip's plane patch is offset from the true surface by ~the radius and the
  /// cylinder residual is what removes that bias. It is a speed/accuracy knob,
  /// not a free switch.
  void setUseCylinders(bool on) { config_.use_cylinders = on; }
  /// Also extract cylinders from the **source** cloud and use the radius-ratio
  /// (3D-3D) residual instead of the absolute one. ON by default; turning it off
  /// keeps the target model but saves one extraction per frame (~2-5 % of a
  /// frame). See PipelineConfig::use_source_cylinders.
  void setUseSourceCylinders(bool on) { config_.use_source_cylinders = on; }
  /// Per-point (k-NN) plane model of the target: ON by default. This one is a
  /// per-frame switch only (its index is built with the map, which is cheap);
  /// turning it off leaves the voxel-plane and cylinder terms.
  void setUsePointPlanes(bool on) { config_.use_point_planes = on; }

  /// Enable/disable the initial-guess search used for loop closure without a
  /// prior: hypotheses over yaw [-yaw_deg, +yaw_deg] and a translation box of
  /// half width `translation_range` are scored on the coarsest level.
  void setSearchInitialGuess(bool on, double translation_range = 0.0, double yaw_deg = 0.0,
                             int translation_steps = 3, int yaw_steps = 12,
                             int max_hypotheses = 2) {
    config_.search_initial_guess = on;
    config_.search_translation = translation_range;
    config_.search_yaw_deg = yaw_deg;
    config_.search_translation_steps = translation_steps;
    config_.search_yaw_steps = yaw_steps;
    config_.max_hypotheses = max_hypotheses;
  }

  const PipelineConfig& getConfig() const { return config_; }
  PipelineConfig& getConfig() { return config_; }

  // ------------------------------------------------------- scan-to-map reuse
  /// Builds the target side of the pipeline once (pyramid, cylinders, k-NN plane
  /// index, metric index) and keeps it for the following alignToPreparedTarget()
  /// calls. That is the scan-to-map case: a SLAM submap stays the reference while
  /// consecutive scans are registered into it, so ~25 % of the per-frame work
  /// (the map build) does not have to be repeated.
  ///
  /// Rebuilds only when needed: the cache key is the target cloud, its
  /// intensities and the *map-affecting* settings (voxel size, level cascade,
  /// map integrator, cylinder/plane models). Per-frame settings (weights,
  /// iteration counts, source sampling, validation gates) can be changed between
  /// frames without invalidating anything.
  void prepareTarget();
  /// True when a prepared map matching the current target and settings exists.
  bool hasPreparedTarget() const;
  /// Registers against the prepared target, building or refreshing it first if
  /// the target or a map-affecting setting changed. The result is bit-identical
  /// to align() on the same inputs. Returns the same value as
  /// isAlignmentValid().
  bool alignToPreparedTarget(const Isometry3d& initial_guess);
  bool alignToPreparedTarget() { return alignToPreparedTarget(Isometry3d::Identity()); }
  /// How many times the target side has been built (1 = the map was reused for
  /// every frame after the first). A growing count means the target or a
  /// map-affecting setting keeps changing, i.e. the cache is not helping.
  int getPreparedMapBuilds() const { return prepared_builds_; }
  /// The prepared target (empty before the first prepareTarget()).
  const PreparedMap& getPreparedMap() const { return prepared_; }

  // ---------------------------------------------------------------- alignment
  /// Registers the source against the target, starting from the identity.
  bool align() { return align(Isometry3d::Identity()); }
  /// Registers the source against the target, starting from `initial_guess`
  /// (source -> target frame). Returns the same value as isAlignmentValid().
  bool align(const Isometry3d& initial_guess);

  // ----------------------------------------------------------------- results
  bool hasConverged() const { return result_.converged; }
  /// converged AND enough correspondences (see PipelineConfig).
  bool isAlignmentValid() const { return result_.valid; }
  const Isometry3d& getFinalTransformation() const { return result_.T; }
  const PipelineResult& getResult() const { return result_; }

  double getFitnessScore() const { return result_.fitness_score; }
  double getInlierRatio() const { return result_.inlier_ratio; }
  double getCorrespondenceRatio() const { return result_.correspondence_ratio; }
  /// final_cost / cost at the pose the finest level started from (< 1 = the
  /// refinement helped).
  double getCostRatio() const { return result_.cost_ratio; }
  int getEffectivePoints() const { return result_.effective_points; }
  int getIterations() const { return result_.iterations; }
  double getConditionNumber() const { return result_.condition_number; }
  /// Number of directions that are unobservable (eigenvalue <= ratio * max).
  int getNumDegenerateDirections() const { return result_.num_degenerate; }
  /// Number of weakly observable directions (superset of the degenerate ones).
  int getNumWeakDirections() const { return result_.num_weak; }
  Vector6d getDegeneracyEigenvalues() const { return result_.degeneracy_eigenvalues; }
  Matrix6d getDegeneracyEigenvectors() const { return result_.degeneracy_eigenvectors; }
  bool intensityWasUsed() const { return result_.intensity_used; }
  double getElapsedTimeMs() const { return result_.elapsed_ms; }
  const std::vector<LevelReport>& getLevelReports() const { return result_.levels; }
  const std::vector<double>& getHypothesisCosts() const { return result_.hypothesis_costs; }

 private:
  const Matrix3X* target_ = nullptr;
  const Matrix3X* source_ = nullptr;
  const std::vector<double>* target_intensity_ = nullptr;
  const std::vector<double>* source_intensity_ = nullptr;
  PipelineConfig config_;
  PipelineResult result_;
  PreparedMap prepared_;
  std::uint64_t prepared_signature_ = 0;
  int prepared_builds_ = 0;
};

/// One-shot convenience wrapper (see Registration); geometry only.
PipelineResult registerClouds(const Matrix3X& target, const Matrix3X& source,
                              const Isometry3d& initial_guess, const PipelineConfig& config);

/// One-shot convenience wrapper with optional intensity channels.
PipelineResult registerClouds(const Matrix3X& target, const std::vector<double>* target_intensity,
                              const Matrix3X& source, const std::vector<double>* source_intensity,
                              const Isometry3d& initial_guess, const PipelineConfig& config);

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_API_H_
