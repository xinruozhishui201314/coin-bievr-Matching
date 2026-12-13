// SPDX-License-Identifier: BSD-3-Clause

#include "scenes/scene_generator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>

namespace scene {

namespace {

constexpr double kPi = 3.14159265358979323846;

Eigen::Matrix3d yawRotation(double yaw) {
  Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
  R << std::cos(yaw), -std::sin(yaw), 0.0, std::sin(yaw), std::cos(yaw), 0.0, 0.0, 0.0, 1.0;
  return R;
}

bool intersectGround(const Primitive& p, const Eigen::Vector3d& o, const Eigen::Vector3d& d,
                     double t_max, double& t, Eigen::Vector3d& n) {
  if (std::abs(d.z()) < 1e-9) return false;
  const double t_plane = (p.center.z() - o.z()) / d.z();
  if (t_plane <= 1e-6 || t_plane > t_max) return false;
  t = t_plane;
  n = Eigen::Vector3d(0.0, 0.0, 1.0);
  return true;
}

bool intersectBox(const Primitive& p, const Eigen::Vector3d& o, const Eigen::Vector3d& d,
                  double t_max, double& t, Eigen::Vector3d& n) {
  const Eigen::Matrix3d R = yawRotation(p.yaw);
  const Eigen::Vector3d o_local = R.transpose() * (o - p.center);
  const Eigen::Vector3d d_local = R.transpose() * d;

  double tmin = 1e-6;
  double tmax = t_max;
  int axis = -1;
  double sign = 0.0;
  for (int k = 0; k < 3; ++k) {
    const double half = p.half_extents(k);
    if (std::abs(d_local(k)) < 1e-9) {
      if (std::abs(o_local(k)) > half) return false;
      continue;
    }
    double t1 = (-half - o_local(k)) / d_local(k);
    double t2 = (half - o_local(k)) / d_local(k);
    double s = -1.0;
    if (t1 > t2) {
      std::swap(t1, t2);
      s = 1.0;
    }
    if (t1 > tmin) {
      tmin = t1;
      axis = k;
      sign = s;
    }
    tmax = std::min(tmax, t2);
    if (tmin > tmax) return false;
  }
  if (axis < 0) return false;
  t = tmin;
  Eigen::Vector3d n_local = Eigen::Vector3d::Zero();
  n_local(axis) = sign;
  n = R * n_local;
  return true;
}

bool intersectCylinder(const Primitive& p, const Eigen::Vector3d& o, const Eigen::Vector3d& d,
                       double t_max, double& t, Eigen::Vector3d& n) {
  const Eigen::Vector3d oc(o.x() - p.center.x(), o.y() - p.center.y(), 0.0);
  const Eigen::Vector3d dc(d.x(), d.y(), 0.0);
  const double a = dc.squaredNorm();
  if (a < 1e-12) return false;
  const double b = 2.0 * oc.dot(dc);
  const double c = oc.squaredNorm() - p.radius * p.radius;
  const double disc = b * b - 4.0 * a * c;
  if (disc < 0.0) return false;
  const double sq = std::sqrt(disc);
  double t0 = (-b - sq) / (2.0 * a);
  if (t0 <= 1e-6) t0 = (-b + sq) / (2.0 * a);
  if (t0 <= 1e-6 || t0 > t_max) return false;
  const Eigen::Vector3d hit = o + t0 * d;
  if (hit.z() < p.center.z() || hit.z() > p.center.z() + p.height) return false;
  t = t0;
  n = Eigen::Vector3d(hit.x() - p.center.x(), hit.y() - p.center.y(), 0.0).normalized();
  return true;
}

bool intersectEllipsoid(const Primitive& p, const Eigen::Vector3d& o, const Eigen::Vector3d& d,
                        double t_max, double& t, Eigen::Vector3d& n) {
  const Eigen::Vector3d radii = p.half_extents;
  const Eigen::Vector3d oc = (o - p.center).cwiseQuotient(radii);
  const Eigen::Vector3d dc = d.cwiseQuotient(radii);
  const double a = dc.squaredNorm();
  if (a < 1e-12) return false;
  const double b = 2.0 * oc.dot(dc);
  const double c = oc.squaredNorm() - 1.0;
  const double disc = b * b - 4.0 * a * c;
  if (disc < 0.0) return false;
  const double sq = std::sqrt(disc);
  double t0 = (-b - sq) / (2.0 * a);
  if (t0 <= 1e-6) t0 = (-b + sq) / (2.0 * a);
  if (t0 <= 1e-6 || t0 > t_max) return false;
  t = t0;
  const Eigen::Vector3d hit = o + t0 * d;
  n = (hit - p.center).cwiseQuotient(radii.cwiseAbs2()).normalized();
  return true;
}

double albedoAt(const Primitive& p, const Eigen::Vector3d& hit_world, const Eigen::Vector3d& dir) {
  double albedo = p.albedo;
  if (p.texture > 0.0) {
    // Smooth, non periodic-looking texture: product of sines with irrational
    // frequencies so that the pattern does not repeat over the scene.
    const double s = p.texture_scale;
    const double tex = std::sin(hit_world.x() * 2.3 * s + 0.7) * std::sin(hit_world.y() * 1.9 * s) *
                       std::sin(hit_world.z() * 2.7 * s + 1.3);
    albedo *= (1.0 + p.texture * tex);
  }
  if (p.window_spacing > 0.0 && p.type == PrimitiveType::kBox) {
    // Vertical facade: dark windows on a regular grid, per-facade phase.
    const Eigen::Matrix3d R = yawRotation(p.yaw);
    const Eigen::Vector3d local = R.transpose() * (hit_world - p.center);
    const double u = (std::abs(local.x()) > p.half_extents.x() - 1e-3) ? local.y() : local.x();
    const double win = p.window_spacing;
    const double fu = std::fmod(std::abs(u) + 0.31 * p.id, win) / win;
    const double fz = std::fmod(local.z() + p.half_extents.z() + 0.17 * p.id, win) / win;
    if (fu > 0.35 && fu < 0.85 && fz > 0.3 && fz < 0.8) albedo *= 0.35;
  }
  (void)dir;
  return std::max(0.02, std::min(1.0, albedo));
}

double clampd(double v, double lo, double hi) { return std::max(lo, std::min(hi, v)); }

}  // namespace

void Scene::clear() {
  primitives_.clear();
  next_id_ = 1;
}

int Scene::addGround(double z, double albedo, double texture, double texture_scale, double z_limit) {
  Primitive p;
  p.type = PrimitiveType::kGround;
  p.center = Eigen::Vector3d(0.0, 0.0, z);
  p.albedo = albedo;
  p.texture = texture;
  p.texture_scale = texture_scale;
  p.half_extents = Eigen::Vector3d(1e4, 1e4, 0.0);
  p.id = next_id_++;
  (void)z_limit;
  primitives_.push_back(p);
  return p.id;
}

int Scene::addBox(const Eigen::Vector3d& center, const Eigen::Vector3d& half_extents, double yaw,
                  double albedo, double texture, double window_spacing) {
  Primitive p;
  p.type = PrimitiveType::kBox;
  p.center = center;
  p.half_extents = half_extents;
  p.yaw = yaw;
  p.albedo = albedo;
  p.texture = texture;
  p.window_spacing = window_spacing;
  p.id = next_id_++;
  primitives_.push_back(p);
  return p.id;
}

int Scene::addCylinder(const Eigen::Vector3d& base_center, double radius, double height,
                       double albedo, double texture) {
  Primitive p;
  p.type = PrimitiveType::kCylinder;
  p.center = base_center;
  p.radius = radius;
  p.height = height;
  p.albedo = albedo;
  p.texture = texture;
  p.id = next_id_++;
  primitives_.push_back(p);
  return p.id;
}

int Scene::addEllipsoid(const Eigen::Vector3d& center, const Eigen::Vector3d& radii, double albedo,
                        double texture, double roughness) {
  Primitive p;
  p.type = PrimitiveType::kEllipsoid;
  p.center = center;
  p.half_extents = radii;
  p.albedo = albedo;
  p.texture = texture;
  p.roughness = roughness;
  p.id = next_id_++;
  primitives_.push_back(p);
  return p.id;
}

bool Scene::intersect(const Eigen::Vector3d& origin, const Eigen::Vector3d& dir, double t_max,
                      double& t_hit, Eigen::Vector3d& normal,
                      const Primitive*& hit_primitive) const {
  double best = t_max;
  bool found = false;
  for (const Primitive& p : primitives_) {
    double t = 0.0;
    Eigen::Vector3d n = Eigen::Vector3d::UnitZ();
    bool ok = false;
    switch (p.type) {
      case PrimitiveType::kGround:
        ok = intersectGround(p, origin, dir, best, t, n);
        break;
      case PrimitiveType::kBox:
        ok = intersectBox(p, origin, dir, best, t, n);
        break;
      case PrimitiveType::kCylinder:
        ok = intersectCylinder(p, origin, dir, best, t, n);
        break;
      case PrimitiveType::kEllipsoid:
        ok = intersectEllipsoid(p, origin, dir, best, t, n);
        break;
    }
    if (ok && t < best) {
      best = t;
      normal = n;
      hit_primitive = &p;
      found = true;
    }
  }
  t_hit = best;
  return found;
}

Cloud Scene::render(const Eigen::Isometry3d& T_world_sensor, const ScanParams& params,
                    bool in_sensor_frame) const {
  Cloud cloud;
  cloud.reserve(static_cast<size_t>(params.rings) * params.azimuths);
  std::mt19937 rng(params.seed);
  std::normal_distribution<double> gauss(0.0, 1.0);
  std::uniform_real_distribution<double> uni(0.0, 1.0);

  const Eigen::Matrix3d R = T_world_sensor.linear();
  const Eigen::Vector3d origin = T_world_sensor.translation();

  for (int ring = 0; ring < params.rings; ++ring) {
    const double frac = (params.rings > 1) ? static_cast<double>(ring) / (params.rings - 1) : 0.0;
    const double elev_deg = params.fov_up_deg + (params.fov_down_deg - params.fov_up_deg) * frac;
    const double elev = elev_deg * kPi / 180.0;
    const double az_offset = params.add_azimuth_jitter ? uni(rng) * 2.0 * kPi / params.azimuths : 0.0;
    for (int a = 0; a < params.azimuths; ++a) {
      const double az = 2.0 * kPi * static_cast<double>(a) / params.azimuths + az_offset;
      Eigen::Vector3d dir_sensor(std::cos(elev) * std::cos(az), std::cos(elev) * std::sin(az),
                                 std::sin(elev));
      const Eigen::Vector3d dir = R * dir_sensor;

      double t = 0.0;
      Eigen::Vector3d normal = Eigen::Vector3d::UnitZ();
      const Primitive* primitive = nullptr;
      if (!intersect(origin, dir, params.max_range, t, normal, primitive)) continue;
      if (t < params.min_range) continue;

      Eigen::Vector3d hit = origin + t * dir;
      if (primitive->roughness > 0.0) {
        // Foliage: displace along the surface normal to break the smooth silhouette.
        hit += normal * (primitive->roughness * (uni(rng) - 0.5));
      }
      const double range = (hit - origin).norm();

      const double cos_inc = clampd(std::abs(normal.dot(dir)), 0.02, 1.0);
      double intensity = 255.0 * albedoAt(*primitive, hit, dir) * std::pow(cos_inc, 0.8) *
                         clampd(params.ref_range / range, 0.35, 1.6) * params.intensity_gain;
      intensity *= (1.0 + params.intensity_noise * gauss(rng));
      intensity = clampd(intensity, 0.0, 255.0);

      Point point;
      const double noisy_range = range + params.range_noise_std * gauss(rng);
      Eigen::Vector3d sensor_hit = dir * noisy_range;
      if (!in_sensor_frame) sensor_hit = origin + sensor_hit;
      else sensor_hit = R.transpose() * sensor_hit;
      point.x = sensor_hit.x();
      point.y = sensor_hit.y();
      point.z = sensor_hit.z();
      point.i = intensity;
      cloud.push_back(point);
    }
  }
  return cloud;
}

bool Scene::rayCast(const Eigen::Vector3d& origin, const Eigen::Vector3d& direction, double t_max,
                    double& t_hit, Eigen::Vector3d& normal, int& primitive_id) const {
  const Primitive* p = nullptr;
  const bool ok = intersect(origin, direction.normalized(), t_max, t_hit, normal, p);
  primitive_id = ok ? p->id : -1;
  return ok;
}

bool Scene::querySurface(const Eigen::Vector3d& p, double& distance,
                         Eigen::Vector3d& normal) const {
  double best = std::numeric_limits<double>::max();
  bool found = false;
  for (const Primitive& prim : primitives_) {
    double d = std::numeric_limits<double>::max();
    Eigen::Vector3d n = Eigen::Vector3d::UnitZ();
    switch (prim.type) {
      case PrimitiveType::kGround: {
        d = std::abs(p.z() - prim.center.z());
        n = Eigen::Vector3d::UnitZ();
        break;
      }
      case PrimitiveType::kBox: {
        const Eigen::Matrix3d R = yawRotation(prim.yaw);
        const Eigen::Vector3d l = R.transpose() * (p - prim.center);
        const Eigen::Vector3d q = l.cwiseAbs() - prim.half_extents;
        if (q.maxCoeff() <= 0.0) {
          int axis = 0;
          double best_abs = -1.0;
          for (int k = 0; k < 3; ++k) {
            const double dist = prim.half_extents(k) - std::abs(l(k));
            if (dist > best_abs) {
              best_abs = dist;
              axis = k;
            }
          }
          d = best_abs;
          n = R.col(axis) * ((l(axis) >= 0.0) ? 1.0 : -1.0);
        } else {
          const Eigen::Vector3d qc = q.cwiseMax(0.0);
          d = qc.norm();
          Eigen::Vector3d nn = Eigen::Vector3d::Zero();
          nn = (q.array() > 0.0).select(q, 0.0);
          if (nn.norm() > 1e-9) {
            nn.normalize();
            n = R * nn;
          }
        }
        break;
      }
      case PrimitiveType::kCylinder: {
        const double r = std::hypot(p.x() - prim.center.x(), p.y() - prim.center.y());
        const double radial = r - prim.radius;
        const double z = p.z() - prim.center.z();
        const double axial = std::max(prim.center.z() - p.z(), p.z() - (prim.center.z() + prim.height));
        if (radial > 0.0 || axial > 0.0) {
          d = std::sqrt(std::max(radial, 0.0) * std::max(radial, 0.0) +
                        std::max(axial, 0.0) * std::max(axial, 0.0));
        } else {
          d = std::max(radial, axial);
        }
        n = Eigen::Vector3d(p.x() - prim.center.x(), p.y() - prim.center.y(), 0.0).normalized();
        break;
      }
      case PrimitiveType::kEllipsoid: {
        const Eigen::Vector3d radii = prim.half_extents;
        const Eigen::Vector3d s = (p - prim.center).cwiseQuotient(radii);
        const double k = s.norm();
        if (k > 1e-9) {
          n = (s.cwiseQuotient(radii)).normalized();
          d = (k - 1.0) * (p - prim.center).norm() / std::max(k, 1e-6);
        }
        break;
      }
    }
    if (d < best) {
      best = d;
      normal = n;
      found = true;
    }
  }
  distance = best;
  return found;
}

void poseError(const Eigen::Isometry3d& estimated, const Eigen::Isometry3d& ground_truth,
               double& translation_error, double& rotation_error_deg) {
  const Eigen::Isometry3d delta = ground_truth.inverse() * estimated;
  translation_error = delta.translation().norm();
  const double cos_angle = std::max(-1.0, std::min(1.0, 0.5 * (delta.linear().trace() - 1.0)));
  rotation_error_deg = std::acos(cos_angle) * 180.0 / kPi;
}

Eigen::Matrix<double, 3, Eigen::Dynamic> toPointMatrix(const Cloud& cloud) {
  Eigen::Matrix<double, 3, Eigen::Dynamic> points(3, static_cast<Eigen::Index>(cloud.size()));
  for (size_t i = 0; i < cloud.size(); ++i) {
    points(0, static_cast<Eigen::Index>(i)) = cloud[i].x;
    points(1, static_cast<Eigen::Index>(i)) = cloud[i].y;
    points(2, static_cast<Eigen::Index>(i)) = cloud[i].z;
  }
  return points;
}

std::vector<double> toIntensities(const Cloud& cloud) {
  std::vector<double> intensities(cloud.size());
  for (size_t i = 0; i < cloud.size(); ++i) intensities[i] = cloud[i].i;
  return intensities;
}

// ---------------------------------------------------------------------------
// Presets
// ---------------------------------------------------------------------------

Scene makeParkScene(unsigned seed, double size) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  Scene scene;
  scene.addGround(0.0, 0.34, 0.35, 1.1);

  // Trees: trunk + crown blobs. Positions on a jittered grid so that no two
  // scenes are identical but trees stay reasonably spaced.
  const int grid = static_cast<int>(std::max(3.0, size / 7.0));
  const double step = size / grid;
  const double half = size * 0.5;
  for (int gx = 0; gx < grid; ++gx) {
    for (int gy = 0; gy < grid; ++gy) {
      if (uni(rng) < 0.45) continue;
      const double x = -half + (gx + 0.5) * step + (uni(rng) - 0.5) * 0.6 * step;
      const double y = -half + (gy + 0.5) * step + (uni(rng) - 0.5) * 0.6 * step;
      const double h = 3.0 + 3.5 * uni(rng);
      const double r = 0.12 + 0.12 * uni(rng);
      scene.addCylinder(Eigen::Vector3d(x, y, 0.0), r, h * 0.65, 0.28, 0.1);
      const int blobs = 3 + static_cast<int>(uni(rng) * 3);
      for (int b = 0; b < blobs; ++b) {
        const Eigen::Vector3d c(x + (uni(rng) - 0.5) * 2.2, y + (uni(rng) - 0.5) * 2.2,
                                h * 0.6 + uni(rng) * h * 0.45);
        const double rr = 0.9 + 1.0 * uni(rng);
        scene.addEllipsoid(c, Eigen::Vector3d(rr, rr, rr * 0.8), 0.42, 0.45, 0.12);
      }
    }
  }

  // Benches / small boxes and a couple of larger structures.
  for (int i = 0; i < 6; ++i) {
    const double x = (uni(rng) - 0.5) * size * 0.8;
    const double y = (uni(rng) - 0.5) * size * 0.8;
    scene.addBox(Eigen::Vector3d(x, y, 0.45), Eigen::Vector3d(0.9, 0.28, 0.45), uni(rng) * 3.14,
                 0.5, 0.1);
  }
  for (int i = 0; i < 2; ++i) {
    const double x = (uni(rng) - 0.5) * size * 0.7;
    const double y = (uni(rng) - 0.5) * size * 0.7;
    scene.addBox(Eigen::Vector3d(x, y, 1.4), Eigen::Vector3d(2.5, 2.0, 1.4), uni(rng) * 3.14, 0.62,
                 0.12, 0.0);
  }
  // Thin poles: strong vertical structure which constrains yaw.
  for (int i = 0; i < 4; ++i) {
    scene.addCylinder(Eigen::Vector3d((uni(rng) - 0.5) * size * 0.9, (uni(rng) - 0.5) * size * 0.9,
                                      0.0),
                      0.09, 4.0, 0.6, 0.05);
  }
  return scene;
}

Scene makeGroveScene(unsigned seed, double size) {
  // A park with *dense* vegetation: many more trunks/crowns than makeParkScene,
  // plus a layer of grass tufts and shrubs. Grass is the honest stress test for
  // a plane-based matcher and for odometry-style methods at the same time: it is
  // a few centimetres tall, has no usable normal, is partially transparent to a
  // LiDAR beam and moves with the wind, so the point clouds contain a large
  // fraction of points that *cannot* be registered. The scene keeps the same
  // >=3 m open aisle around both sensor origins as the other presets (geometry
  // within ~1.5 patch voxels of the sensor blinds the scan).
  Scene scene = makeParkScene(seed, size);
  std::mt19937 rng(seed * 7919u + 13u);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  const double half = size * 0.5;
  const auto in_aisle = [&](double x, double y) {
    // Keep a 3 m corridor around the two sensor positions (0,0) and (5,1).
    const double d0 = std::hypot(x, y);
    const double d1 = std::hypot(x - 5.0, y - 1.0);
    return d0 < 3.0 || d1 < 3.0;
  };

  // Dense tree ring: trunk + 2-3 crown blobs, 2.5-7 m tall.
  for (int i = 0; i < 55; ++i) {
    const double x = (uni(rng) - 0.5) * 2.0 * half * 0.92;
    const double y = (uni(rng) - 0.5) * 2.0 * half * 0.92;
    if (in_aisle(x, y)) continue;
    const double h = 2.5 + 4.5 * uni(rng);
    const double r = 0.10 + 0.10 * uni(rng);
    scene.addCylinder(Eigen::Vector3d(x, y, 0.0), r, h * 0.6, 0.25, 0.12);
    const int blobs = 2 + static_cast<int>(uni(rng) * 2);
    for (int b = 0; b < blobs; ++b) {
      const Eigen::Vector3d c(x + (uni(rng) - 0.5) * 1.6, y + (uni(rng) - 0.5) * 1.6,
                              h * 0.55 + uni(rng) * h * 0.5);
      const double rr = 0.6 + 0.8 * uni(rng);
      scene.addEllipsoid(c, Eigen::Vector3d(rr, rr, rr * 0.75), 0.40, 0.55, 0.10);
    }
  }

  // Grass tufts and shrubs: low, wide, high-albedo-variation clutter. Individually
  // they are below the patch resolution; collectively they are a large fraction
  // of the returns and a strong test of the robust loss.
  for (int i = 0; i < 260; ++i) {
    const double x = (uni(rng) - 0.5) * 2.0 * half * 0.95;
    const double y = (uni(rng) - 0.5) * 2.0 * half * 0.95;
    if (in_aisle(x, y)) continue;
    const double h = 0.06 + 0.30 * uni(rng);
    const double r = 0.15 + 0.25 * uni(rng);
    scene.addEllipsoid(Eigen::Vector3d(x, y, h * 0.5), Eigen::Vector3d(r, r, h), 0.30 + 0.3 * uni(rng),
                       0.9, 0.05);
  }
  return scene;
}

Scene makeBuildingScene(unsigned seed, double size) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  Scene scene;
  scene.addGround(0.0, 0.3, 0.15, 3.0);

  // Two rows of buildings forming a street.
  const double street_half = 7.0;
  for (int side = -1; side <= 1; side += 2) {
    double along = -size * 0.5;
    while (along < size * 0.5) {
      const double width = 6.0 + 8.0 * uni(rng);
      const double depth = 6.0 + 6.0 * uni(rng);
      const double height = 8.0 + 14.0 * uni(rng);
      const double x = side * (street_half + depth * 0.5 + 1.0 + 2.0 * uni(rng));
      const double y = along + width * 0.5;
      scene.addBox(Eigen::Vector3d(x, y, height * 0.5), Eigen::Vector3d(depth * 0.5, width * 0.5,
                                                                       height * 0.5),
                   0.0, 0.62, 0.12, 2.4);
      along += width + 1.0 + 2.0 * uni(rng);
    }
  }

  // Cars along the street, poles, sidewalks, trees.
  for (int i = 0; i < 8; ++i) {
    const double y = (uni(rng) - 0.5) * size * 0.8;
    const double x = (uni(rng) < 0.5 ? -1.0 : 1.0) * (2.5 + 2.0 * uni(rng));
    scene.addBox(Eigen::Vector3d(x, y, 0.75), Eigen::Vector3d(0.9, 2.2, 0.75), 0.0, 0.45, 0.2);
  }
  for (int i = 0; i < 8; ++i) {
    const double y = -size * 0.5 + size * i / 8.0;
    scene.addCylinder(Eigen::Vector3d((i % 2 == 0 ? -1.0 : 1.0) * (street_half - 0.5), y, 0.0), 0.1,
                      6.0, 0.55, 0.05);
  }
  for (int i = 0; i < 6; ++i) {
    const double x = (uni(rng) - 0.5) * size;
    const double y = (uni(rng) - 0.5) * size;
    scene.addCylinder(Eigen::Vector3d(x, y, 0.0), 0.14, 3.0, 0.3, 0.1);
    scene.addEllipsoid(Eigen::Vector3d(x, y, 4.0), Eigen::Vector3d(1.2, 1.2, 1.0), 0.4, 0.4, 0.1);
  }
  return scene;
}

Scene makeMultiBuildingScene(unsigned seed, double spacing) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  Scene scene;
  scene.addGround(0.0, 0.3, 0.15, 3.0);

  // 2 x 2 blocks on a grid: the streets therefore run in both x and y, so the
  // facades give normals in both horizontal directions (unlike a single street,
  // where every facade normal is perpendicular to the street axis).
  for (int bx = -1; bx <= 1; bx += 2) {
    for (int by = -1; by <= 1; by += 2) {
      const double w = 9.0 + 5.0 * uni(rng);
      const double d = 9.0 + 5.0 * uni(rng);
      const double h = 10.0 + 12.0 * uni(rng);
      const double cx = bx * (spacing * 0.5 + w * 0.5);
      const double cy = by * (spacing * 0.5 + d * 0.5);
      scene.addBox(Eigen::Vector3d(cx, cy, h * 0.5), Eigen::Vector3d(w * 0.5, d * 0.5, h * 0.5),
                   0.0, 0.55 + 0.2 * uni(rng), 0.12, 2.4);
    }
  }
  // Street furniture in the crossing, so the ground is not the only near feature.
  for (int i = 0; i < 6; ++i) {
    const double x = (uni(rng) - 0.5) * spacing * 0.6;
    const double y = (uni(rng) - 0.5) * spacing * 0.6;
    scene.addCylinder(Eigen::Vector3d(x, y, 0.0), 0.12, 4.0, 0.35, 0.1);
    scene.addBox(Eigen::Vector3d(x + 1.5, y + 1.0, 0.75), Eigen::Vector3d(0.9, 2.2, 0.75), 0.0, 0.5,
                 0.2);
  }
  return scene;
}

Scene makeIndustrialScene(unsigned seed, double size) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  Scene scene;
  scene.addGround(0.0, 0.32, 0.18, 2.0);

  // Warehouse: a long shed with a pitched look (two boxes), corrugated walls.
  scene.addBox(Eigen::Vector3d(-size * 0.32, 8.0, 4.0), Eigen::Vector3d(9.0, 7.0, 4.0), 0.0, 0.6, 0.35,
               2.6);
  scene.addBox(Eigen::Vector3d(-size * 0.32, 8.0, 8.6), Eigen::Vector3d(9.2, 7.2, 0.6), 0.0, 0.55,
               0.3, 2.0);

  // Container yard: stacked and yaw-rotated boxes, the classic port texture.
  for (int i = 0; i < 12; ++i) {
    const double x = -size * 0.05 + 12.0 * (i % 4) + 2.0 * uni(rng);
    const double y = -size * 0.35 + 9.0 * (i / 4) + 1.5 * uni(rng);
    const double yaw = (uni(rng) - 0.5) * 0.25;
    const int layers = 1 + static_cast<int>(uni(rng) * 3.0);
    for (int layer = 0; layer < layers; ++layer) {
      scene.addBox(Eigen::Vector3d(x, y, 1.3 + 2.6 * layer), Eigen::Vector3d(3.0, 1.2, 1.3), yaw, 0.45,
                   0.45, 0.9);
    }
  }

  // Pipe rack: two levels of parallel pipes plus the supporting columns.
  for (int i = 0; i < 5; ++i) {
    const double y = -size * 0.4 + 6.0 * i;
    for (int k = 0; k < 3; ++k) {
      const double z = 2.2 + 0.8 * k;
      scene.addCylinder(Eigen::Vector3d(12.0, y, z), 0.18, 16.0, 0.62, 0.2);
    }
    scene.addBox(Eigen::Vector3d(12.0, y, 1.1), Eigen::Vector3d(0.3, 0.3, 1.1), 0.0, 0.5, 0.2);
  }

  // Tanks (vertical cylinders with a cap), well away from the sensor aisle.
  for (int i = 0; i < 3; ++i) {
    const double cx = -16.0 + 10.0 * i;
    const double cy = -size * 0.32;
    scene.addCylinder(Eigen::Vector3d(cx, cy, 0.0), 3.0, 9.0, 0.7, 0.12);
    scene.addEllipsoid(Eigen::Vector3d(cx, cy, 9.0), Eigen::Vector3d(3.0, 3.0, 0.8), 0.7, 0.1, 0.0);
  }
  for (int i = 0; i < 6; ++i) {
    scene.addBox(Eigen::Vector3d(4.0 + 3.0 * (i % 3), 2.0 + 4.0 * (i / 3), 0.7),
                 Eigen::Vector3d(1.1, 1.1, 0.7), 0.3 * uni(rng), 0.5, 0.4);
  }
  // Light poles.
  for (int i = 0; i < 5; ++i) {
    scene.addCylinder(Eigen::Vector3d(-4.0 + 9.0 * i, 14.0, 0.0), 0.12, 8.0, 0.4, 0.1);
  }
  return scene;
}

Scene makeDegenerateFieldScene(unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  Scene scene;
  scene.addGround(0.0, 0.3, 0.5, 0.7);
  for (int i = 0; i < 2; ++i) {
    scene.addCylinder(Eigen::Vector3d((uni(rng) - 0.5) * 30.0, (uni(rng) - 0.5) * 30.0, 0.0), 0.12,
                      3.0, 0.5, 0.05);
  }
  return scene;
}

Scene makeCorridorScene(unsigned seed) {
  (void)seed;
  Scene scene;
  scene.addGround(0.0, 0.35, 0.4, 1.0);
  scene.addBox(Eigen::Vector3d(0.0, 3.2, 1.5), Eigen::Vector3d(40.0, 0.2, 1.8), 0.0, 0.6, 0.3);
  scene.addBox(Eigen::Vector3d(0.0, -3.2, 1.5), Eigen::Vector3d(40.0, 0.2, 1.8), 0.0, 0.6, 0.3);
  scene.addBox(Eigen::Vector3d(0.0, 0.0, 3.3), Eigen::Vector3d(40.0, 3.2, 0.2), 0.0, 0.55, 0.2);
  return scene;
}

}  // namespace scene
