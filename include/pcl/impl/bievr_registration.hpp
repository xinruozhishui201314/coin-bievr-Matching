// SPDX-License-Identifier: BSD-3-Clause
//
// Implementation of pcl::BIEVRRegistration (header only, like every PCL
// registration class).

#ifndef PCL_BIEVR_REGISTRATION_IMPL_H_
#define PCL_BIEVR_REGISTRATION_IMPL_H_

#include <cmath>
#include <vector>

#include <pcl/bievr_registration.h>

namespace pcl {

namespace detail {

/// Copies `cloud` (restricted to `indices` when given) into a 3xN matrix,
/// dropping non-finite points, and optionally collects the intensity channel.
template <typename PointT>
Eigen::Index copyCloudToMatrix(const pcl::PointCloud<PointT>& cloud, const pcl::Indices* indices,
                               bievr::Matrix3X& out, std::vector<double>* intensity) {
  const std::size_t n = indices != nullptr ? indices->size() : cloud.size();
  out.resize(3, static_cast<Eigen::Index>(n));
  const bool with_intensity =
      intensity != nullptr && BievrIntensity<PointT>::available;
  if (with_intensity) intensity->resize(n);
  Eigen::Index m = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const PointT& p = cloud[indices != nullptr ? (*indices)[i] : i];
    const double x = static_cast<double>(p.x);
    const double y = static_cast<double>(p.y);
    const double z = static_cast<double>(p.z);
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) continue;
    out.col(m) = Eigen::Vector3d(x, y, z);
    if (with_intensity) (*intensity)[static_cast<std::size_t>(m)] = BievrIntensity<PointT>::get(p);
    ++m;
  }
  if (m != static_cast<Eigen::Index>(n)) {
    out.conservativeResize(3, m);
    if (with_intensity) intensity->resize(static_cast<std::size_t>(m));
  }
  return m;
}

}  // namespace detail

template <typename PointSource, typename PointTarget, typename Scalar>
void BIEVRRegistration<PointSource, PointTarget, Scalar>::computeTransformation(
    PointCloudSource& output, const Matrix4& guess) {
  this->converged_ = false;
  if (!this->initCompute()) {
    PCL_ERROR("[pcl::BIEVRRegistration::computeTransformation] initCompute failed.\n");
    return;
  }

  // ---------------------------------------------------------------- conversion
  const bool has_target_intensity = detail::BievrIntensity<PointTarget>::available;
  const bool has_source_intensity = detail::BievrIntensity<PointSource>::available;
  const bool use_intensity = use_intensity_ && has_target_intensity && has_source_intensity;

  bievr::Matrix3X target_points;
  bievr::Matrix3X source_points;
  std::vector<double> target_intensity;
  std::vector<double> source_intensity;
  // `indices_` is filled by initCompute() with all indices when the user did not
  // restrict the source cloud.
  const pcl::Indices* source_indices =
      this->indices_ && !this->indices_->empty() ? this->indices_.get() : nullptr;
  const Eigen::Index n_target = detail::copyCloudToMatrix(
      *this->target_, nullptr, target_points, use_intensity ? &target_intensity : nullptr);
  const Eigen::Index n_source = detail::copyCloudToMatrix(
      *this->input_, source_indices, source_points, use_intensity ? &source_intensity : nullptr);
  if (n_target == 0 || n_source == 0) {
    PCL_ERROR("[pcl::BIEVRRegistration::computeTransformation] empty input cloud.\n");
    return;
  }

  // --------------------------------------------------------------- alignment
  config_.voxel_size = voxel_size_;
  config_.pixel_size = pixel_size_;
  config_.use_intensity = use_intensity;
  const Eigen::Isometry3d guess_eigen(guess.template cast<double>());
  result_ = bievr::align(target_points, use_intensity ? &target_intensity : nullptr,
                         source_points, use_intensity ? &source_intensity : nullptr, guess_eigen,
                         config_);

  // ---------------------------------------------------------------- results
  this->final_transformation_ = result_.T.matrix().template cast<Scalar>();
  this->transformation_ = this->final_transformation_;
  this->converged_ = result_.converged;
  this->nr_iterations_ = result_.iterations;

  if (verbosity_) {
    PCL_INFO(
        "[pcl::BIEVRRegistration] converged=%d valid=%d iters=%d corr=%.3f eff=%d fit=%.4f "
        "degen=%d weak=%d t=%.1fms\n",
        static_cast<int>(this->converged_), static_cast<int>(result_.valid), result_.iterations,
        result_.correspondence_ratio, result_.effective_points, result_.fitness_score,
        result_.num_degenerate, result_.num_weak, result_.elapsed_ms);
  }

  // PCL registers into `output`: the transformed source cloud.
  output.resize(this->input_->size());
  for (std::size_t i = 0; i < this->input_->size(); ++i) output[i] = (*this->input_)[i];
  pcl::transformPointCloud(output, output, this->final_transformation_);

  if (!result_.valid) {
    PCL_DEBUG(
        "[pcl::BIEVRRegistration::computeTransformation] alignment not valid "
        "(correspondence_ratio=%.3f, effective=%d).\n",
        result_.correspondence_ratio, result_.effective_points);
  }
}

template <typename PointSource, typename PointTarget, typename Scalar>
double BIEVRRegistration<PointSource, PointTarget, Scalar>::getFitnessScore(double max_range) {
  if (!this->input_ || !this->target_ || this->target_->empty() || this->input_->empty()) {
    return std::numeric_limits<double>::max();
  }
  bievr::Matrix3X target_points;
  detail::copyCloudToMatrix(*this->target_, nullptr, target_points, nullptr);
  if (target_points.cols() == 0) return std::numeric_limits<double>::max();
  bievr::NearestNeighborIndex index;
  index.build(target_points);

  const Eigen::Isometry3d T = result_.T;
  double sum = 0.0;
  std::size_t nr = 0;
  for (const auto& p : *this->input_) {
    const Eigen::Vector3d q = T * Eigen::Vector3d(static_cast<double>(p.x),
                                                 static_cast<double>(p.y),
                                                 static_cast<double>(p.z));
    double squared = 0.0;
    Eigen::Index nearest = 0;
    if (!index.nearest(q, squared, nearest)) continue;
    const double distance = std::sqrt(squared);
    if (distance <= max_range) {
      sum += distance;
      ++nr;
    }
  }
  if (nr == 0) return std::numeric_limits<double>::max();
  return sum / static_cast<double>(nr);
}

}  // namespace pcl

#endif  // PCL_BIEVR_REGISTRATION_IMPL_H_
