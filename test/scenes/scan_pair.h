// SPDX-License-Identifier: BSD-3-Clause
//
// Builds ground-truth scan pairs / submaps for the tests and benchmarks.
//
// Convention (the same one the library uses):
//   * every cloud is expressed in the frame of the sensor that captured it,
//     except the target cloud, which is expressed in the *target sensor frame*;
//   * `T_target_source` maps a source point into the target frame, so a
//     registration started at `T_target_source` is started at the exact
//     solution.

#ifndef BIEVR_TEST_SCAN_PAIR_H_
#define BIEVR_TEST_SCAN_PAIR_H_

#include <Eigen/Geometry>

#include <string>

#include "scenes/scene_generator.h"

namespace scene {

struct ScanPair {
  Cloud target;                      ///< target frame (possibly an accumulated submap)
  Cloud source;                      ///< source sensor frame
  Eigen::Isometry3d T_target_source = Eigen::Isometry3d::Identity();
  int num_target_scans = 0;
  int num_source_scans = 0;
};

struct PairOptions {
  /// Number of scans accumulated into the target (a loop-closure "submap").
  int target_scans = 5;
  /// Number of scans accumulated into the source (a "query" keyframe).
  int source_scans = 1;
  /// Spacing of the jitter used when accumulating several scans [m].
  double submap_jitter = 0.35;
  /// Enable/disable the intensity channel (target and source share the model).
  bool with_intensity = true;
  /// Relative intensity gain of the source scan (models sensor/calibration drift).
  double source_intensity_gain = 1.0;
  double source_range_noise = 0.02;
  double target_range_noise = 0.02;
  unsigned seed = 1;
};

/// Renders a target submap around `T_world_target` and a source cloud at
/// `T_world_source`, both from the same scene, and returns them together with
/// the exact relative transform.
ScanPair makeScanPair(const Scene& scene, const ScanParams& params,
                      const Eigen::Isometry3d& T_world_target,
                      const Eigen::Isometry3d& T_world_source, const PairOptions& options);

}  // namespace scene

#endif  // BIEVR_TEST_SCAN_PAIR_H_
