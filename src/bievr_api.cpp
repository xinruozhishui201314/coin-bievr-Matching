// SPDX-License-Identifier: BSD-3-Clause

#include "pcl_bievr/bievr_api.h"

namespace bievr {

bool Registration::align(const Isometry3d& initial_guess) {
  if (target_ == nullptr || source_ == nullptr) {
    result_ = PipelineResult();
    result_.T = initial_guess;
    return false;
  }
  // A target without a matching intensity vector must not silently use stale
  // data: pass nullptr in that case.
  const std::vector<double>* target_intensity =
      (target_intensity_ != nullptr && target_intensity_->size() ==
                                           static_cast<size_t>(target_->cols()))
          ? target_intensity_
          : nullptr;
  const std::vector<double>* source_intensity =
      (source_intensity_ != nullptr && source_intensity_->size() ==
                                           static_cast<size_t>(source_->cols()))
          ? source_intensity_
          : nullptr;
  result_ = bievr::align(*target_, target_intensity, *source_, source_intensity, initial_guess,
                         config_);
  return result_.valid;
}

PipelineResult registerClouds(const Matrix3X& target, const Matrix3X& source,
                              const Isometry3d& initial_guess, const PipelineConfig& config) {
  return bievr::align(target, nullptr, source, nullptr, initial_guess, config);
}

PipelineResult registerClouds(const Matrix3X& target, const std::vector<double>* target_intensity,
                              const Matrix3X& source, const std::vector<double>* source_intensity,
                              const Isometry3d& initial_guess, const PipelineConfig& config) {
  return bievr::align(target, target_intensity, source, source_intensity, initial_guess, config);
}

}  // namespace bievr
