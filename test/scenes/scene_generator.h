// SPDX-License-Identifier: BSD-3-Clause
//
// Procedural LiDAR scene generator used by the tests and benchmarks.
//
// The generator ray-casts analytic primitives (ground, boxes, cylinders,
// ellipsoids) so that every scan has a known ground truth pose, known surface
// normals and a physically motivated intensity model:
//
//   I = 255 * albedo * cos(incidence)^0.8 * clamp(ref_range / range) * gain * noise
//
// Both the albedo texture and the incidence/range dependence make intensity
// non-trivial, which is what the photometric term of COIN-BIEVR is meant to
// exploit, and the per-scan `gain` models the fact that intensities of two
// different scans are never perfectly calibrated.

#ifndef BIEVR_TEST_SCENE_GENERATOR_H_
#define BIEVR_TEST_SCENE_GENERATOR_H_

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cstdint>
#include <string>
#include <vector>

namespace scene {

struct Point {
  double x = 0, y = 0, z = 0, i = 0;
};

using Cloud = std::vector<Point>;

struct ScanParams {
  int rings = 64;             ///< vertical channels
  int azimuths = 1024;        ///< horizontal samples
  double fov_up_deg = 20.0;   ///< upper vertical field of view
  double fov_down_deg = -25.0;
  double min_range = 1.5;
  double max_range = 70.0;
  double range_noise_std = 0.02;   ///< 1 sigma range noise [m]
  double intensity_noise = 0.06;   ///< relative intensity noise (1 sigma)
  double intensity_gain = 1.0;     ///< per-scan multiplicative gain
  double ref_range = 20.0;         ///< range at which intensity is unaffected
  unsigned seed = 1;
  bool add_azimuth_jitter = true;  ///< small per-ring azimuth offset (sensor like)
};

enum class PrimitiveType { kGround = 0, kBox = 1, kCylinder = 2, kEllipsoid = 3 };

struct Primitive {
  PrimitiveType type = PrimitiveType::kBox;
  Eigen::Vector3d center = Eigen::Vector3d::Zero();
  Eigen::Vector3d half_extents = Eigen::Vector3d(0.5, 0.5, 0.5);  ///< box
  double yaw = 0.0;         ///< rotation about z for boxes
  double radius = 0.2;      ///< cylinder / ellipsoid (x radius)
  double height = 1.0;      ///< cylinder height above `center`
  double albedo = 0.6;      ///< base reflectivity in [0, 1]
  double texture = 0.0;     ///< albedo modulation depth
  double texture_scale = 2.0;  ///< albedo modulation frequency [1/m]
  double window_spacing = 0.0; ///< > 0: grid of darker "windows" on box faces
  int id = 0;

  // Additional geometric noise, used to make foliage look like foliage.
  double roughness = 0.0;
};

class Scene {
 public:
  void clear();
  int addGround(double z = 0.0, double albedo = 0.35, double texture = 0.25,
                double texture_scale = 1.2, double z_limit = -0.5);
  int addBox(const Eigen::Vector3d& center, const Eigen::Vector3d& half_extents, double yaw,
             double albedo, double texture = 0.1, double window_spacing = 0.0);
  int addCylinder(const Eigen::Vector3d& base_center, double radius, double height, double albedo,
                  double texture = 0.05);
  int addEllipsoid(const Eigen::Vector3d& center, const Eigen::Vector3d& radii, double albedo,
                   double texture = 0.3, double roughness = 0.0);

  /// Renders a scan. `T_world_sensor` maps sensor coordinates into the world.
  /// By default the returned points are expressed in the *sensor* frame, i.e.
  /// the frame a real LiDAR driver reports and the frame the registration
  /// consumes; pass `in_sensor_frame = false` to get world coordinates.
  Cloud render(const Eigen::Isometry3d& T_world_sensor, const ScanParams& params,
               bool in_sensor_frame = true) const;

  /// Casts a single ray (used by the tests to validate the renderer).
  bool rayCast(const Eigen::Vector3d& origin, const Eigen::Vector3d& direction, double t_max,
               double& t_hit, Eigen::Vector3d& normal, int& primitive_id) const;

  /// Analytic nearest-surface distance / normal (unused by the registration,
  /// available to tests that want to check map accuracy).
  bool querySurface(const Eigen::Vector3d& p, double& distance, Eigen::Vector3d& normal) const;

  const std::vector<Primitive>& primitives() const { return primitives_; }

 private:
  bool intersect(const Eigen::Vector3d& origin, const Eigen::Vector3d& dir, double t_max,
                 double& t_hit, Eigen::Vector3d& normal, const Primitive*& hit_primitive) const;

  std::vector<Primitive> primitives_;
  int next_id_ = 1;
};

// ---------------------------------------------------------------------------
// Scene presets
// ---------------------------------------------------------------------------

/// Park: undulating ground, trees with foliage, benches, a path, scattered
/// obstacles. Geometrically moderately rich but with long featureless stretches
/// of grass, i.e. the case where pure geometry starts to struggle.
Scene makeParkScene(unsigned seed = 1, double size = 40.0);

/// Dense-vegetation park: the `makeParkScene` layout plus ~55 extra trees and 260
/// grass tufts / shrubs. Grass returns have no usable normal and a large albedo
/// spread, so this is the hardest preset for any plane-based matcher - and it is
/// where an odometry filter's implicit "everything is static and planar" prior
/// falls apart.
Scene makeGroveScene(unsigned seed = 7, double size = 40.0);

/// Urban / building heavy: facades with windows, road, sidewalks, cars, poles.
Scene makeBuildingScene(unsigned seed = 2, double size = 50.0);

/// True multi-building block: a grid of blocks separated by crossing streets,
/// so that the facades are *not* mutually parallel. This is the geometry the
/// "more buildings should be more accurate" intuition is about: a street with
/// two parallel rows of buildings (makeBuildingScene) is observationally a
/// corridor along its axis, because every facade normal lies in the plane
/// perpendicular to the street.
Scene makeMultiBuildingScene(unsigned seed = 4, double spacing = 26.0);

/// Industrial site: warehouses, a container yard (stacked, rotated boxes), pipe
/// racks and tanks. Dense medium scale structure in both horizontal directions,
/// which is the regime a LiDAR loop closure actually meets in a plant or a port.
Scene makeIndustrialScene(unsigned seed = 6, double size = 45.0);

/// Degenerate: an open field with a flat ground plane and only a handful of
/// poles; yaw and the in-plane translation are barely observable.
Scene makeDegenerateFieldScene(unsigned seed = 3);

/// Corridor / tunnel-like: two parallel walls, floor and ceiling. Translation
/// along the corridor axis is unobservable from geometry alone.
Scene makeCorridorScene(unsigned seed = 4);

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Relative pose error: translation [m] and rotation [deg].
void poseError(const Eigen::Isometry3d& estimated, const Eigen::Isometry3d& ground_truth,
               double& translation_error, double& rotation_error_deg);

/// Ground point cloud (Eigen) from a scene cloud.
Eigen::Matrix<double, 3, Eigen::Dynamic> toPointMatrix(const Cloud& cloud);

std::vector<double> toIntensities(const Cloud& cloud);

}  // namespace scene

#endif  // BIEVR_TEST_SCENE_GENERATOR_H_
