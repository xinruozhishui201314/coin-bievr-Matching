// SPDX-License-Identifier: BSD-3-Clause
//
// `pcl::BIEVRRegistration` - the PCL `pcl::Registration` front end of the
// BIEVR / COIN-BIEVR point-to-plane + photometric registration.
//
// It is a drop-in replacement for `pcl::IterativeClosestPoint`,
// `pcl::NormalDistributionsTransform` and
// `pcl::GeneralizedIterativeClosestPoint`:
//
// \code
//   pcl::BIEVRRegistration<pcl::PointXYZI, pcl::PointXYZI> reg;
//   reg.setInputSource (query);          // de-distorted scan / keyframe
//   reg.setInputTarget (submap);         // accumulated map around the candidate
//   reg.setInputVoxelSize (0.5);
//   reg.setUseIntensity (true);          // photometric term (needs .intensity)
//   reg.setSearchInitialGuess (true, 6.0, 30.0);   // no trustworthy prior
//   pcl::PointCloud<pcl::PointXYZI> aligned;
//   reg.align (aligned);                 // or reg.align (aligned, prior_matrix)
//   Eigen::Matrix4f T = reg.getFinalTransformation ();
//   if (reg.isAlignmentValid () && reg.getNumWeakDirections () == 0)
//     addLoopClosure (T, reg.getFitnessScore (), reg.getNumWeakDirections ());
// \endcode
//
// Everything the plain PCL interface provides is supported (input/target,
// indices, max correspondence distance, convergence, final transformation,
// fitness score); the BIEVR specific extras (photometric residuals, pyramid,
// hypothesis search, degeneracy analysis) are exposed through the setters and
// getters below.

#ifndef PCL_BIEVR_REGISTRATION_H_
#define PCL_BIEVR_REGISTRATION_H_

#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <pcl/common/transforms.h>
#include <pcl/console/print.h>
#include <pcl/pcl_macros.h>
#include <pcl/point_cloud.h>
#include <pcl/registration/registration.h>
#include <pcl/type_traits.h>

#include "pcl_bievr/bievr_api.h"

namespace pcl {

namespace detail {

/// Compile-time access to the intensity channel; degrades to "unavailable" for
/// point types without one (e.g. pcl::PointXYZ), in which case the photometric
/// term is silently disabled.
template <typename PointT, typename Enable = void>
struct BievrIntensity {
  static constexpr bool available = false;
  static double get(const PointT&) { return -1.0; }
  static void set(PointT&, double) {}
};

template <typename PointT>
struct BievrIntensity<
    PointT, std::enable_if_t<pcl::traits::has_field<PointT, pcl::fields::intensity>::value>> {
  static constexpr bool available = true;
  static double get(const PointT& p) { return static_cast<double>(p.intensity); }
  static void set(PointT& p, double v) { p.intensity = static_cast<decltype(p.intensity)>(v); }
};

}  // namespace detail

template <typename PointSource, typename PointTarget, typename Scalar = float>
class BIEVRRegistration : public Registration<PointSource, PointTarget, Scalar> {
 public:
  using Base = Registration<PointSource, PointTarget, Scalar>;
  using PointCloudSource = typename Base::PointCloudSource;
  using PointCloudSourcePtr = typename PointCloudSource::Ptr;
  using PointCloudSourceConstPtr = typename PointCloudSource::ConstPtr;
  using PointCloudTarget = typename Base::PointCloudTarget;
  using PointCloudTargetPtr = typename PointCloudTarget::Ptr;
  using PointCloudTargetConstPtr = typename Base::PointCloudTargetConstPtr;
  using Matrix4 = typename Base::Matrix4;
  using Ptr = pcl::shared_ptr<BIEVRRegistration<PointSource, PointTarget, Scalar>>;
  using ConstPtr = pcl::shared_ptr<const BIEVRRegistration<PointSource, PointTarget, Scalar>>;
  using Base::getFitnessScore;  // keep the two-vector overload visible
  using Base::setInputSource;
  using Base::setInputTarget;

  BIEVRRegistration() {
    // The BIEVR search structure is built inside computeTransformation(); skip
    // the (expensive) PCL KD-tree construction over the target cloud.
    this->force_no_recompute_ = true;
    this->force_no_recompute_reciprocal_ = true;
  }
  ~BIEVRRegistration() override = default;

  // ------------------------------------------------------------- PCL interface
  /// Note: non-virtual in PCL >= 1.14 (`Registration::getClassName`), virtual
  /// before that - declared without `override` so both versions compile.
  std::string getClassName() const { return "pcl::BIEVRRegistration"; }

  /// Mean distance from the transformed source points to their nearest target
  /// point, considering only neighbours closer than `max_range`.
  /// Nearest-neighbour fitness score (see pcl::Registration). Implemented with
  /// the BIEVR KD-tree, so it does not need the PCL search module.
  double getFitnessScore(double max_range = std::numeric_limits<double>::max());

  /// `setIndices` (source subset) is inherited unchanged. The two setters below
  /// hide the non-virtual PCL ones so that the values end up in the BIEVR
  /// configuration; note that calling them through a `pcl::Registration&`
  /// reference would hit the PCL members instead.
  void setMaximumIterations(int iterations) { config_.max_iterations = iterations; }
  /// Reject correspondences whose point-to-plane residual exceeds `distance` [m].
  void setMaxCorrespondenceDistance(double distance) {
    config_.max_correspondence_distance = distance;
  }

  // ------------------------------------------------------------- configuration
  /// Voxel edge of the finest pyramid level in metres (default 0.5). Also sets
  /// the pixel size to voxel_size / 10, as in COIN-BIEVR.
  void setInputVoxelSize(double voxel_size) {
    voxel_size_ = voxel_size;
    pixel_size_ = 0.1 * voxel_size;
  }
  double getInputVoxelSize() const { return voxel_size_; }
  void setPixelSize(double pixel_size) { pixel_size_ = pixel_size; }
  double getPixelSize() const { return pixel_size_; }
  /// Number of pyramid levels (default 3; 1 = single resolution).
  void setNumPyramidLevels(int levels) { config_.num_levels = levels; }
  int getNumPyramidLevels() const { return config_.num_levels; }
  void setLevelScale(double scale) { config_.level_scale = scale; }
  /// Enable the photometric (intensity) residual. Requires an `intensity` field
  /// on both point types; otherwise it is ignored.
  void setUseIntensity(bool on) { use_intensity_ = on; }
  bool getUseIntensity() const { return use_intensity_; }
  /// Rescale both intensity channels to [0, 255] (robust percentiles) before
  /// use, which is the convention the default weight is calibrated for.
  void setNormalizeIntensity(bool on) { config_.normalize_intensity = on; }
  void setIntensityWeight(double weight) { config_.intensity_weight = weight; }
  double getIntensityWeight() const { return config_.intensity_weight; }
  void setIntensityMaxRange(double range) { config_.intensity_max_range = range; }
  /// Robust loss: Geman-McClure (default, saturating) or Huber (COIN-BIEVR).
  void setLossType(bievr::LossType loss) { config_.loss = loss; }
  void setLossDelta(double delta) { config_.loss_delta = delta; }
  double getLossDelta() const { return config_.loss_delta; }
  void setSourceDownsampleResolution(double leaf_scale) {
    config_.source_leaf_scale = leaf_scale;
  }
  void setMaxSourcePoints(int64_t n) { config_.max_source_points = n; }
  /// Enable the search over initial-guess hypotheses (loop closure without a
  /// prior): yaw in [-yaw_deg, +yaw_deg], translation box of half width
  /// `translation_range` in x/y/z, scored on the coarsest level.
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
  void setDegeneracyProjection(bool on) { config_.use_degeneracy_projection = on; }
  /// Relative (scaled) eigenvalue below which a direction is frozen (default
  /// 1e-3) and reported as degenerate.
  void setDegeneracyEigenRatio(double ratio) { config_.degeneracy_eigen_ratio = ratio; }
  void setWeakEigenRatio(double ratio) { config_.weak_degeneracy_ratio = ratio; }
  void setMinCorrespondenceRatio(double ratio) { config_.min_correspondence_ratio = ratio; }
  void setComputeFitnessMetrics(bool on) { config_.compute_fitness_metrics = on; }
  void setVerbosity(bool on) { verbosity_ = on; }

  // ------------------------------------------------------------------ results
  bool hasConverged() const { return result_.converged; }
  /// converged AND enough correspondences: use this (not `hasConverged`) to
  /// decide whether a loop closure may be accepted.
  bool isAlignmentValid() const { return result_.valid; }
  double getCorrespondenceRatio() const { return result_.correspondence_ratio; }
  /// final_cost / cost at the pose the finest level started from.
  double getCostRatio() const { return result_.cost_ratio; }
  int getEffectivePoints() const { return result_.effective_points; }
  int getIterations() const { return result_.iterations; }
  double getInlierRatio() const { return result_.inlier_ratio; }
  double getConditionNumber() const { return result_.condition_number; }
  int getNumDegenerateDirections() const { return result_.num_degenerate; }
  int getNumWeakDirections() const { return result_.num_weak; }
  Eigen::Matrix<double, 6, 1> getDegeneracyEigenvalues() const {
    return result_.degeneracy_eigenvalues;
  }
  Eigen::Matrix<double, 6, 6> getDegeneracyEigenvectors() const {
    return result_.degeneracy_eigenvectors;
  }
  bool intensityWasUsed() const { return result_.intensity_used; }
  double getElapsedTimeMs() const { return result_.elapsed_ms; }
  /// Final 4x4 transform (source -> target frame), as in every PCL registration.
  Eigen::Matrix4d getFinalTransformationEigen() const {
    return result_.T.matrix();
  }
  const bievr::PipelineResult& getPipelineResult() const { return result_; }

 protected:
  void computeTransformation(PointCloudSource& output, const Matrix4& guess) override;

 private:
  bievr::PipelineConfig config_;
  bievr::PipelineResult result_;
  double voxel_size_ = 0.5;
  double pixel_size_ = 0.05;
  bool use_intensity_ = true;
  bool verbosity_ = false;
};

}  // namespace pcl

#include "pcl/impl/bievr_registration.hpp"

#endif  // PCL_BIEVR_REGISTRATION_H_
