// SPDX-License-Identifier: BSD-3-Clause

#include "pcl_bievr/bievr_api.h"

namespace bievr {

namespace {

/// The intensity vector to hand to the pipeline: the caller's, but only when it
/// actually matches the cloud (a stale vector must never be mixed into a cloud).
const std::vector<double>* matchingIntensity(const std::vector<double>* intensity,
                                             const Matrix3X& cloud) {
  if (intensity == nullptr) return nullptr;
  return (intensity->size() == static_cast<size_t>(cloud.cols())) ? intensity : nullptr;
}

}  // namespace

void Registration::prepareTarget() {
  if (target_ == nullptr) {
    prepared_ = PreparedMap();
    prepared_signature_ = 0;
    return;
  }
  const std::vector<double>* target_intensity = matchingIntensity(target_intensity_, *target_);
  prepared_ = prepareMap(*target_, target_intensity, config_);
  prepared_signature_ = prepared_.signature();
  ++prepared_builds_;
}

bool Registration::hasPreparedTarget() const {
  return !prepared_.empty() && target_ != nullptr &&
         prepared_signature_ ==
             preparedMapSignature(*target_, matchingIntensity(target_intensity_, *target_), config_);
}

bool Registration::alignToPreparedTarget(const Isometry3d& initial_guess) {
  if (target_ == nullptr || source_ == nullptr) {
    result_ = PipelineResult();
    result_.T = initial_guess;
    return false;
  }
  const std::vector<double>* target_intensity = matchingIntensity(target_intensity_, *target_);
  const std::vector<double>* source_intensity = matchingIntensity(source_intensity_, *source_);
  // The signature covers the target cloud, its intensities and the map-affecting
  // settings, so a frame can change its iteration budget without paying for a
  // rebuild while a changed submap always invalidates.
  if (prepared_.empty() || prepared_signature_ !=
                               preparedMapSignature(*target_, target_intensity, config_)) {
    prepareTarget();
  }
  result_ = registerToMap(prepared_, *source_, source_intensity, initial_guess, config_);
  return result_.valid;
}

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
