// SPDX-License-Identifier: BSD-3-Clause

#include "scenes/scan_pair.h"

#include <cmath>
#include <random>

namespace scene {

namespace {

/// Renders `count` scans around `T_world_sensor` and returns them in the sensor
/// frame of `T_world_sensor` (i.e. the accumulated submap of that keyframe).
Cloud renderSubmap(const Scene& scene, ScanParams params, const Eigen::Isometry3d& T_world_sensor,
                   int count, double jitter, unsigned seed, double range_noise) {
  params.range_noise_std = range_noise;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(-0.5, 0.5);
  Cloud cloud;
  for (int k = 0; k < std::max(1, count); ++k) {
    Eigen::Isometry3d Tk = T_world_sensor;
    if (k > 0) {
      Eigen::Vector3d offset(jitter * uni(rng), jitter * uni(rng), jitter * 0.3 * uni(rng));
      Eigen::AngleAxisd yaw(0.03 * uni(rng), Eigen::Vector3d::UnitZ());
      Tk.translation() += T_world_sensor.linear() * offset;
      Tk.linear() = T_world_sensor.linear() * yaw.toRotationMatrix();
    }
    params.seed = seed + static_cast<unsigned>(k) * 7919u;
    Cloud scan = scene.render(Tk, params);  // sensor frame of Tk
    // Express it in the frame of T_world_sensor.
    const Eigen::Isometry3d T_ref_k = T_world_sensor.inverse() * Tk;
    for (Point& p : scan) {
      const Eigen::Vector3d q = T_ref_k * Eigen::Vector3d(p.x, p.y, p.z);
      p.x = q.x();
      p.y = q.y();
      p.z = q.z();
    }
    cloud.insert(cloud.end(), scan.begin(), scan.end());
  }
  return cloud;
}

}  // namespace

ScanPair makeScanPair(const Scene& scene, const ScanParams& params,
                      const Eigen::Isometry3d& T_world_target,
                      const Eigen::Isometry3d& T_world_source, const PairOptions& options) {
  ScanPair pair;
  ScanParams source_params = params;
  source_params.intensity_gain = params.intensity_gain * options.source_intensity_gain;
  if (!options.with_intensity) {
    // The generator always writes an intensity; callers that want a
    // geometry-only test simply drop the channel.
  }
  pair.target = renderSubmap(scene, params, T_world_target, options.target_scans,
                             options.submap_jitter, options.seed, options.target_range_noise);
  pair.source = renderSubmap(scene, source_params, T_world_source, options.source_scans,
                             options.submap_jitter, options.seed + 100000u,
                             options.source_range_noise);
  pair.T_target_source = T_world_target.inverse() * T_world_source;
  pair.num_target_scans = std::max(1, options.target_scans);
  pair.num_source_scans = std::max(1, options.source_scans);
  return pair;
}

}  // namespace scene
