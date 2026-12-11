// SPDX-License-Identifier: BSD-3-Clause
//
// Smoke test for the PCL front end: the same registration through
// pcl::BIEVRRegistration, with and without an intensity field.
//
//   ./pcl_adapter_smoke_test      (needs -DBIEVR_BUILD_PCL=ON)

#include <cstdio>
#include <vector>

#include <pcl/bievr_registration.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>

#include "scenes/scan_pair.h"

namespace {

int g_failures = 0;

#define CHECK(cond)                                                     \
  do {                                                                  \
    if (!(cond)) {                                                      \
      ++g_failures;                                                     \
      std::printf("    FAILED %s:%d  %s\n", __FILE__, __LINE__, #cond); \
    }                                                                   \
  } while (false)

template <typename PointT>
typename pcl::PointCloud<PointT>::Ptr convert(const scene::Cloud& cloud, bool with_intensity) {
  typename pcl::PointCloud<PointT>::Ptr out(new pcl::PointCloud<PointT>);
  out->reserve(cloud.size());
  for (const scene::Point& p : cloud) {
    PointT q;
    q.x = static_cast<float>(p.x);
    q.y = static_cast<float>(p.y);
    q.z = static_cast<float>(p.z);
    // No-op for point types without an intensity field (see the adapter).
    if (with_intensity) pcl::detail::BievrIntensity<PointT>::set(q, p.i);
    out->push_back(q);
  }
  out->width = static_cast<std::uint32_t>(out->size());
  out->height = 1;
  out->is_dense = true;
  return out;
}

Eigen::Matrix4f initialGuess(const scene::ScanPair& pair) {
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.25, -0.15, 0.05);
  return guess.matrix().cast<float>();
}

}  // namespace

int main() {
  scene::ScanParams params;
  params.rings = 128;
  params.azimuths = 1024;
  params.range_noise_std = 0.02;
  Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
  world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
  Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
  world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
  world_source.linear() =
      Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  scene::PairOptions options;
  options.target_scans = 3;
  const scene::ScanPair pair =
      scene::makeScanPair(scene::makeBuildingScene(2, 50.0), params, world_target, world_source,
                          options);

  // ---------------------------------------------------------------- PointXYZI
  {
    pcl::BIEVRRegistration<pcl::PointXYZI, pcl::PointXYZI> registration;
    registration.setInputTarget(convert<pcl::PointXYZI>(pair.target, true));
    registration.setInputSource(convert<pcl::PointXYZI>(pair.source, true));
    registration.setInputVoxelSize(0.5);
    registration.setUseIntensity(true);
    registration.setMaxCorrespondenceDistance(1.5);
    registration.setMaximumIterations(25);

    pcl::PointCloud<pcl::PointXYZI> aligned;
    registration.align(aligned, initialGuess(pair));

    double translation = 0.0;
    double rotation = 0.0;
    scene::poseError(Eigen::Isometry3d(registration.getFinalTransformationEigen()),
                     pair.T_target_source, translation, rotation);
    std::printf(
        "[PointXYZI] converged=%d valid=%d te=%.2f mm re=%.3f deg corr=%.3f weak=%d "
        "fit=%.3f aligned=%zu\n",
        static_cast<int>(registration.hasConverged()),
        static_cast<int>(registration.isAlignmentValid()), translation * 1000.0, rotation,
        registration.getCorrespondenceRatio(), registration.getNumWeakDirections(),
        registration.getFitnessScore(1.0), aligned.size());
    CHECK(registration.hasConverged());
    CHECK(registration.isAlignmentValid());
    CHECK(registration.intensityWasUsed());
    CHECK(translation < 0.05);
    CHECK(rotation < 0.5);
    CHECK(aligned.size() == pair.source.size());
    CHECK(registration.getFitnessScore(1.0) < 1.0);
  }

  // ----------------------------------------------------------------- PointXYZ
  {
    pcl::BIEVRRegistration<pcl::PointXYZ, pcl::PointXYZ> registration;
    registration.setInputTarget(convert<pcl::PointXYZ>(pair.target, false));
    registration.setInputSource(convert<pcl::PointXYZ>(pair.source, false));
    registration.setUseIntensity(true);  // silently ignored without the field
    pcl::PointCloud<pcl::PointXYZ> aligned;
    registration.align(aligned, initialGuess(pair));
    double translation = 0.0;
    double rotation = 0.0;
    scene::poseError(Eigen::Isometry3d(registration.getFinalTransformationEigen()),
                     pair.T_target_source, translation, rotation);
    std::printf("[PointXYZ]  converged=%d valid=%d te=%.2f mm re=%.3f deg intensity_used=%d\n",
                static_cast<int>(registration.hasConverged()),
                static_cast<int>(registration.isAlignmentValid()), translation * 1000.0, rotation,
                static_cast<int>(registration.intensityWasUsed()));
    CHECK(registration.hasConverged());
    CHECK(!registration.intensityWasUsed());
    CHECK(translation < 0.05);
  }

  // ------------------------------------------------------------ failed inputs
  {
    pcl::BIEVRRegistration<pcl::PointXYZI, pcl::PointXYZI> registration;
    pcl::PointCloud<pcl::PointXYZI> aligned;
    registration.align(aligned);  // no input at all
    CHECK(!registration.hasConverged());
  }

  std::printf("%s\n", g_failures == 0 ? "pcl_adapter_smoke_test: OK" : "pcl_adapter_smoke_test: FAILED");
  return g_failures == 0 ? 0 : 1;
}
