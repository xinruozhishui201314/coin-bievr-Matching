// SPDX-License-Identifier: BSD-3-Clause
//
// Cylinder extraction; see bievr_cylinder.h for the rationale, the pipeline it
// follows and the limitations.

#include "pcl_bievr/bievr_cylinder.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>

namespace bievr {

namespace {

int64_t floordiv(double v, double s) { return static_cast<int64_t>(std::floor(v / s)); }

struct NodeKey {
  int64_t slab = 0, u = 0, v = 0;
  bool operator==(const NodeKey& o) const { return slab == o.slab && u == o.u && v == o.v; }
};

struct NodeHash {
  size_t operator()(const NodeKey& k) const {
    uint64_t h = static_cast<uint64_t>(k.slab) * 0x9E3779B97F4A7C15ull;
    h ^= static_cast<uint64_t>(k.u) * 0xC2B2AE3D27D4EB4Full;
    h ^= static_cast<uint64_t>(k.v) * 0x165667B19E3779F9ull + (h >> 31);
    return static_cast<size_t>(h ^ (h >> 29));
  }
};

// Kasa algebraic circle fit followed by Gauss-Newton on the geometric distance.
// Points are 2-D coordinates in the plane perpendicular to the cylinder axis.
// Returns false when the system is degenerate (collinear points, no circle).
bool fitCircle(const std::vector<Eigen::Vector2d>& q, double* cx, double* cy, double* radius) {
  const size_t n = q.size();
  if (n < 8) return false;
  double mx = 0.0, my = 0.0;
  for (const auto& p : q) {
    mx += p.x();
    my += p.y();
  }
  mx /= static_cast<double>(n);
  my /= static_cast<double>(n);
  double sxx = 0.0, sxy = 0.0, syy = 0.0, sxz = 0.0, syz = 0.0, sz = 0.0;
  for (const auto& p : q) {
    const double x = p.x() - mx;
    const double y = p.y() - my;
    const double z = x * x + y * y;
    sxx += x * x;
    sxy += x * y;
    syy += y * y;
    sxz += x * z;
    syz += y * z;
    sz += z;
  }
  // With the points centred, the normal equations decouple:
  //   [sxx sxy; sxy syy] [a; b] = [sxz; syz],  c = sz / n,
  // where a circle through the points satisfies x*a + y*b + c = x^2 + y^2, i.e.
  // (a, b, c) = (2cx, 2cy, r^2 - cx^2 - cy^2). Solved in closed form.
  const double det = sxx * syy - sxy * sxy;
  const double scale = std::max(1.0, sxx + syy);
  if (std::abs(det) < 1e-12 * scale * scale) return false;  // collinear points
  const double a = (sxz * syy - syz * sxy) / det;
  const double b = (syz * sxx - sxz * sxy) / det;
  const double c = sz / static_cast<double>(n);
  // The algebraic solution is expressed around the centroid; the geometric
  // refinement below works in the original frame, so shift it once here.
  double ccx = 0.5 * a + mx;
  double ccy = 0.5 * b + my;
  double rr = std::sqrt(std::max(0.0, c + 0.25 * (a * a + b * b)));
  if (!std::isfinite(rr) || rr <= 1e-6) return false;

  for (int iter = 0; iter < 10; ++iter) {
    double h00 = 0.0, h01 = 0.0, h02 = 0.0, h11 = 0.0, h12 = 0.0, h22 = 0.0;
    double g0 = 0.0, g1 = 0.0, g2 = 0.0;
    for (const auto& p : q) {
      const double dx = p.x() - ccx;
      const double dy = p.y() - ccy;
      const double dist = std::sqrt(dx * dx + dy * dy);
      if (dist < 1e-9) continue;
      const double residual = dist - rr;
      const double jx = -dx / dist, jy = -dy / dist, jr = -1.0;
      h00 += jx * jx;
      h01 += jx * jy;
      h02 += jx * jr;
      h11 += jy * jy;
      h12 += jy * jr;
      h22 += jr * jr;
      g0 += jx * residual;
      g1 += jy * residual;
      g2 += jr * residual;
    }
    Eigen::Matrix3d H;
    H << h00, h01, h02, h01, h11, h12, h02, h12, h22;
    H.diagonal().array() += 1e-6;
    const Eigen::Vector3d delta = -H.ldlt().solve(Eigen::Vector3d(g0, g1, g2));
    if (!delta.allFinite()) break;
    ccx += delta.x();
    ccy += delta.y();
    rr += delta.z();
    if (delta.norm() < 1e-8) break;
  }
  if (!(rr > 1e-6) || !std::isfinite(rr)) return false;
  *cx = ccx;
  *cy = ccy;
  *radius = rr;
  return true;
}

struct CellKey {
  int64_t u = 0, v = 0;
  bool operator==(const CellKey& o) const { return u == o.u && v == o.v; }
};

struct CellHash {
  size_t operator()(const CellKey& k) const {
    const uint64_t a = static_cast<uint64_t>(k.u) * 0x9E3779B97F4A7C15ull;
    const uint64_t b = static_cast<uint64_t>(k.v) * 0xC2B2AE3D27D4EB4Full;
    return static_cast<size_t>(a ^ (b >> 29) ^ (b << 17));
  }
};

}  // namespace

SourceCylinderBinding bindSourceCylinders(const Matrix3X& source,
                                          const std::vector<Cylinder>& source_cylinders,
                                          const std::vector<Cylinder>& target_cylinders,
                                          const Isometry3d& T, const CylinderBindingConfig& config) {
  SourceCylinderBinding binding;
  binding.cylinder_of_point.assign(static_cast<size_t>(source.cols()), -1);
  binding.radial_distance.assign(static_cast<size_t>(source.cols()), 0.0);
  binding.target_of_cylinder.assign(source_cylinders.size(), -1);
  if (source_cylinders.empty() || source.cols() == 0) return binding;

  // --- 3D-3D association, from the pose the level starts at. The rotation moves
  // the source axis into the target frame; the axis *lines* then have to
  // coincide. No radius enters this test except as a loose sanity ratio.
  const Matrix3d R = T.linear();
  const Vector3d t = T.translation();
  const double cos_max = std::cos(config.max_axis_angle_deg * M_PI / 180.0);
  for (size_t a = 0; a < source_cylinders.size(); ++a) {
    const Cylinder& s_cyl = source_cylinders[a];
    const Vector3d s_axis = (R * s_cyl.axis).normalized();
    const Vector3d s_center = R * s_cyl.center + t;
    int best = -1;
    double best_distance = std::numeric_limits<double>::infinity();
    for (size_t b = 0; b < target_cylinders.size(); ++b) {
      const Cylinder& t_cyl = target_cylinders[b];
      if (std::abs(s_axis.dot(t_cyl.axis)) < cos_max) continue;
      const double ratio = t_cyl.radius / std::max(1e-9, s_cyl.radius);
      if (ratio < config.min_radius_ratio || ratio > config.max_radius_ratio) continue;
      // Distance between two (nearly) parallel lines: perpendicular offset of the
      // centres, minus the component along the common axis.
      Vector3d d = s_center - t_cyl.center;
      d -= t_cyl.axis.dot(d) * t_cyl.axis;
      const double distance = d.norm();
      if (distance < best_distance) {
        best_distance = distance;
        best = static_cast<int>(b);
      }
    }
    if (best >= 0 && best_distance <= config.max_line_distance) {
      binding.target_of_cylinder[a] = best;
    }
  }

  // --- per-point binding to the source cylinders (a source point keeps its own
  // relative position, so its radial distance is fixed here, in the source frame).
  for (Eigen::Index i = 0; i < source.cols(); ++i) {
    const Vector3d p = source.col(i);
    double best_residual = config.gate;
    int best = -1;
    double best_radial = 0.0;
    for (size_t a = 0; a < source_cylinders.size(); ++a) {
      const Cylinder& s_cyl = source_cylinders[a];
      const double axial = s_cyl.axial(p);
      if (axial < s_cyl.t_min - config.axial_margin || axial > s_cyl.t_max + config.axial_margin) {
        continue;
      }
      const double radial = s_cyl.radial(p);
      const double residual = std::abs(radial - s_cyl.radius);
      if (residual <= best_residual) {
        best_residual = residual;
        best = static_cast<int>(a);
        best_radial = radial;
      }
    }
    binding.cylinder_of_point[static_cast<size_t>(i)] = best;
    binding.radial_distance[static_cast<size_t>(i)] = best_radial;
  }
  return binding;
}

std::vector<Cylinder> extractCylinders(const Matrix3X& points, const CylinderConfig& config) {
  std::vector<Cylinder> cylinders;
  const Eigen::Index n = points.cols();
  if (n < static_cast<Eigen::Index>(config.min_points)) return cylinders;

  const double slab = std::max(0.05, config.slab_thickness);
  const double cell = std::max(0.05, config.cell_size);
  const double max_footprint = std::max(0.2, config.max_footprint);
  const int min_slab_points = std::max(1, config.min_slab_points);

  std::vector<int> stack_axes{2};  // vertical first: poles, trunks
  if (config.horizontal_pipes) {
    stack_axes.push_back(0);
    stack_axes.push_back(1);
  }

  for (const int stack_axis : stack_axes) {
    const int ua = (stack_axis + 1) % 3;
    const int va = (stack_axis + 2) % 3;

    // ------------------------------------------------------- 1) slabs x cells
    // A pole occupies one or two cells per slab; a wall, the ground or a crown
    // occupies hundreds. The footprint cap below is what turns that into an
    // object detector, and it is why the seeding needs no PCA: a 0.25 m patch of
    // a 15 cm pole is *planar*, so a thin-voxel test seeds on walls instead.
    std::unordered_map<int64_t, std::vector<int>> by_slab;
    by_slab.reserve(static_cast<size_t>(n / 16) + 16);
    for (Eigen::Index i = 0; i < n; ++i) {
      const Vector3d p = points.col(i);
      if (!p.allFinite()) continue;
      by_slab[floordiv(p(stack_axis), slab)].push_back(static_cast<int>(i));
    }
    if (by_slab.empty()) continue;

    std::vector<int64_t> slab_keys;
    slab_keys.reserve(by_slab.size());
    for (const auto& kv : by_slab) slab_keys.push_back(kv.first);
    std::sort(slab_keys.begin(), slab_keys.end());

    struct SlabCluster {
      int64_t slab = 0;
      Vector3d centroid = Vector3d::Zero();
      Eigen::Vector2d centroid_uv = Eigen::Vector2d::Zero();
      std::vector<int> points;
    };

    std::vector<SlabCluster> clusters;
    std::vector<CellKey> queue;
    std::unordered_map<CellKey, std::vector<int>, CellHash> grid;
    std::unordered_map<CellKey, char, CellHash> visited;
    for (const int64_t key : slab_keys) {
      const std::vector<int>& ids = by_slab[key];
      grid.clear();
      visited.clear();
      grid.reserve(ids.size() / 2 + 8);
      for (const int id : ids) {
        const Vector3d p = points.col(id);
        grid[CellKey{floordiv(p(ua), cell), floordiv(p(va), cell)}].push_back(id);
      }
      for (const auto& kv : grid) {
        if (visited.count(kv.first) != 0) continue;
        // Breadth-first flood fill over the 8-neighbourhood. The whole component
        // is consumed (so every cell is visited once in total); the bounding box
        // then decides whether it may become a pole.
        queue.clear();
        queue.push_back(kv.first);
        visited[kv.first] = 1;
        int64_t min_u = kv.first.u, max_u = kv.first.u;
        int64_t min_v = kv.first.v, max_v = kv.first.v;
        SlabCluster cluster;
        cluster.slab = key;
        Vector3d sum = Vector3d::Zero();
        size_t head = 0;
        while (head < queue.size()) {
          const CellKey c = queue[head++];
          auto it = grid.find(c);
          if (it != grid.end()) {
            for (const int id : it->second) {
              cluster.points.push_back(id);
              sum += points.col(id);
            }
          }
          min_u = std::min(min_u, c.u);
          max_u = std::max(max_u, c.u);
          min_v = std::min(min_v, c.v);
          max_v = std::max(max_v, c.v);
          for (int du = -1; du <= 1; ++du) {
            for (int dv = -1; dv <= 1; ++dv) {
              if (du == 0 && dv == 0) continue;
              const CellKey nb{c.u + du, c.v + dv};
              if (grid.find(nb) == grid.end()) continue;
              if (visited.count(nb) != 0) continue;
              visited[nb] = 1;
              queue.push_back(nb);
            }
          }
        }
        if (cluster.points.size() < static_cast<size_t>(min_slab_points)) continue;
        const double width_u = static_cast<double>(max_u - min_u + 1) * cell;
        const double width_v = static_cast<double>(max_v - min_v + 1) * cell;
        if (width_u > max_footprint || width_v > max_footprint) continue;
        const double m = static_cast<double>(cluster.points.size());
        cluster.centroid = sum / m;
        cluster.centroid_uv = Eigen::Vector2d(cluster.centroid(ua), cluster.centroid(va));
        clusters.push_back(std::move(cluster));
      }
    }
    if (clusters.empty()) continue;

    // ------------------------------------------------ 2) vertical region growing
    std::vector<int> parent(clusters.size());
    for (size_t i = 0; i < parent.size(); ++i) parent[i] = static_cast<int>(i);
    std::vector<int> rank(parent.size(), 0);
    const auto find = [&parent, &rank](int i) {
      while (parent[static_cast<size_t>(i)] != i) {
        parent[static_cast<size_t>(i)] =
            parent[static_cast<size_t>(parent[static_cast<size_t>(i)])];
        i = parent[static_cast<size_t>(i)];
      }
      return i;
    };
    const auto unite = [&](int a, int b) {
      int ra = find(a), rb = find(b);
      if (ra == rb) return;
      if (rank[static_cast<size_t>(ra)] < rank[static_cast<size_t>(rb)]) std::swap(ra, rb);
      parent[static_cast<size_t>(rb)] = ra;
      if (rank[static_cast<size_t>(ra)] == rank[static_cast<size_t>(rb)]) {
        ++rank[static_cast<size_t>(ra)];
      }
    };
    // Clusters are produced slab by slab in ascending slab order, so a window
    // walk over the vector is enough.
    for (size_t i = 0; i < clusters.size(); ++i) {
      const int64_t slab_i = clusters[i].slab;
      for (size_t j = i + 1; j < clusters.size(); ++j) {
        if (clusters[j].slab <= slab_i) continue;  // same slab: never link
        if (clusters[j].slab > slab_i + config.max_gap_slabs) break;
        if ((clusters[j].centroid_uv - clusters[i].centroid_uv).norm() > config.link_shift) continue;
        unite(static_cast<int>(i), static_cast<int>(j));
      }
    }

    std::unordered_map<int, std::vector<int>> groups;
    for (size_t i = 0; i < clusters.size(); ++i) {
      groups[find(static_cast<int>(i))].push_back(static_cast<int>(i));
    }

    // ---------------------------------------------------------- 3) model fit
    std::vector<int> members;
    std::vector<Vector3d> slab_centroids;
    for (const auto& kv : groups) {
      members.clear();
      slab_centroids.clear();
      for (const int ci : kv.second) {
        const SlabCluster& c = clusters[static_cast<size_t>(ci)];
        members.insert(members.end(), c.points.begin(), c.points.end());
        slab_centroids.push_back(c.centroid);
      }
      if (members.size() < static_cast<size_t>(config.min_points)) continue;
      if (slab_centroids.size() < 2) continue;

      // Axis: total least squares line through the per-slab centroids. The
      // surface centroids of a leaning pole drift linearly with height, so this
      // is what gives the axis a tilt.
      Vector3d axis = Vector3d::Unit(static_cast<int>(stack_axis));
      {
        Vector3d mean = Vector3d::Zero();
        for (const auto& c : slab_centroids) mean += c;
        mean /= static_cast<double>(slab_centroids.size());
        Matrix3d cov = Matrix3d::Zero();
        for (const auto& c : slab_centroids) {
          const Vector3d d = c - mean;
          cov.noalias() += d * d.transpose();
        }
        Eigen::SelfAdjointEigenSolver<Matrix3d> eig(cov);
        if (eig.info() == Eigen::Success) {
          Vector3d dir = eig.eigenvectors().col(2).normalized();
          if (dir.dot(axis) < 0.0) dir = -dir;
          const double tilt = std::acos(std::max(-1.0, std::min(1.0, dir.dot(axis))));
          if (tilt <= config.max_tilt_deg * M_PI / 180.0) axis = dir;
        }
      }

      // ------------------------------------------------------ 3b) trimmed fit
      // The group is not pure: the slab clusters of a pole also hold grass, a
      // wall behind it, foliage above/below. Fitting once and keeping everything
      // within a fixed tolerance leaves that contamination in the model -
      // measured: -6 mm mean radius error on the park/grove/all scenes, because
      // the extra points pull the circle. The fix is the standard trimmed
      // refit: fit, keep the points close to the model, refit on those, and
      // tighten the tolerance as the RMS drops.
      Vector3d center = Vector3d::Zero();
      double radius = 0.0;
      bool fitted = false;
      double tol = 0.05;
      std::vector<int> inlier_ids;
      std::vector<Eigen::Vector2d> q;
      for (int round = 0; round < 3; ++round) {
        const Vector3d e0 = axis.unitOrthogonal();
        const Vector3d e1 = axis.cross(e0).normalized();
        if (!fitted) {
          inlier_ids = members;  // the first fit sees the whole group
        } else {
          inlier_ids.clear();
          for (const int id : members) {
            const Vector3d d = points.col(id) - center;
            const Vector3d perp = d - axis.dot(d) * axis;
            if (std::abs(perp.norm() - radius) <= tol) inlier_ids.push_back(id);
          }
        }
        q.clear();
        q.reserve(inlier_ids.size());
        for (const int id : inlier_ids) {
          const Vector3d p = points.col(id);
          q.emplace_back(e0.dot(p), e1.dot(p));
        }
        double cx = 0.0, cy = 0.0;
        if (!fitCircle(q, &cx, &cy, &radius)) break;
        center = cx * e0 + cy * e1;
        fitted = true;
        // Inliers of this model (2-D radial distance in the same plane).
        std::vector<int> next;
        next.reserve(inlier_ids.size());
        double sum_sq = 0.0;
        for (size_t k = 0; k < inlier_ids.size(); ++k) {
          const double radial = (q[k] - Eigen::Vector2d(cx, cy)).norm() - radius;
          if (std::abs(radial) > tol) continue;
          next.push_back(inlier_ids[k]);
          sum_sq += radial * radial;
        }
        if (next.size() < static_cast<size_t>(config.min_points)) break;
        const double rms_now = std::sqrt(sum_sq / static_cast<double>(next.size()));
        inlier_ids.swap(next);
        tol = std::max(0.012, 2.5 * rms_now);
        // Refine the axis from the radial normals of the inliers: every surface
        // normal of a cylinder is perpendicular to its axis, so the axis is the
        // direction of *smallest* normal covariance. (The point covariance is
        // biased on an arc: its largest eigenvector is the chord tangent.)
        Matrix3d normal_cov = Matrix3d::Zero();
        for (const int id : inlier_ids) {
          const Vector3d d = points.col(id) - center;
          const Vector3d perp = d - axis.dot(d) * axis;
          const double len = perp.norm();
          if (len < 1e-6) continue;
          const Vector3d nrm = perp / len;
          normal_cov.noalias() += nrm * nrm.transpose();
        }
        Eigen::SelfAdjointEigenSolver<Matrix3d> eig_n(normal_cov);
        if (eig_n.info() == Eigen::Success) {
          Vector3d dir = eig_n.eigenvectors().col(0).normalized();
          if (dir.dot(axis) < 0.0) dir = -dir;
          const double tilt = std::acos(std::max(-1.0, std::min(1.0, dir.dot(axis))));
          if (tilt < 10.0 * M_PI / 180.0) axis = dir;  // a refinement, not a jump
        }
      }
      if (!fitted || !(radius > 0.0) || !std::isfinite(radius)) continue;
      if (radius < config.min_radius || radius > config.max_radius) continue;
      if (inlier_ids.size() < static_cast<size_t>(config.min_points)) continue;
      if (static_cast<double>(inlier_ids.size()) <
          config.min_inlier_ratio * static_cast<double>(members.size())) {
        continue;
      }

      // --------------------------------------------- 4) validation of the model
      // Everything below is computed on the trimmed inlier set, so `rms` is a
      // meaningful surface-quality number and the gates are not satisfiable by
      // accumulation of background points.
      int inliers = 0;
      double t_min = std::numeric_limits<double>::infinity();
      double t_max = -std::numeric_limits<double>::infinity();
      double sum_sq = 0.0;
      const Vector3d ref = axis.unitOrthogonal();
      const Vector3d ref2 = axis.cross(ref).normalized();
      std::vector<double> angles;
      angles.reserve(inlier_ids.size());
      const double final_tol = std::max(0.02, 1.5 * tol);
      for (const int id : inlier_ids) {
        const Vector3d d = points.col(id) - center;
        const double t = axis.dot(d);
        const Vector3d perp = d - t * axis;
        const double radial = perp.norm() - radius;
        if (std::abs(radial) > final_tol) continue;
        ++inliers;
        t_min = std::min(t_min, t);
        t_max = std::max(t_max, t);
        sum_sq += radial * radial;
        angles.push_back(std::atan2(ref2.dot(perp), ref.dot(perp)));
      }
      if (inliers < config.min_points) continue;
      const double rms = std::sqrt(sum_sq / static_cast<double>(inliers));
      const double span = t_max - t_min;
      std::sort(angles.begin(), angles.end());
      double widest_gap = 0.0;
      for (size_t k = 1; k < angles.size(); ++k) {
        widest_gap = std::max(widest_gap, angles[k] - angles[k - 1]);
      }
      if (angles.size() > 1) {
        widest_gap = std::max(widest_gap, 2.0 * M_PI - (angles.back() - angles.front()));
      }
      const double coverage = angles.size() < 2 ? 0.0 : 360.0 - widest_gap * 180.0 / M_PI;
      if (span < config.min_length) continue;
      if (rms > config.max_rms) continue;
      if (coverage < config.min_coverage_deg) continue;

      Cylinder cylinder;
      cylinder.axis = axis.normalized();
      cylinder.radius = radius;
      const double t_mid = 0.5 * (t_min + t_max);
      cylinder.center = center + t_mid * cylinder.axis;
      cylinder.t_min = t_min - t_mid;
      cylinder.t_max = t_max - t_mid;
      cylinder.num_points = inliers;
      cylinder.rms = rms;
      cylinder.coverage_deg = coverage;
      cylinder.score = static_cast<double>(inliers) * std::min(1.0, coverage / 180.0) / (rms + 1e-3);
      cylinders.push_back(cylinder);
    }
  }

  // ------------------------------------------------ 5) duplicate suppression
  std::sort(cylinders.begin(), cylinders.end(),
            [](const Cylinder& a, const Cylinder& b) { return a.score > b.score; });
  std::vector<Cylinder> kept;
  kept.reserve(cylinders.size());
  for (const Cylinder& c : cylinders) {
    bool duplicate = false;
    for (const Cylinder& k : kept) {
      if (std::abs(c.axis.dot(k.axis)) < 0.95) continue;
      const Vector3d d = c.center - k.center;
      const double axial = std::abs(k.axis.dot(d));
      const double radial = (d - k.axis.dot(d) * k.axis).norm();
      const double reach = 0.5 * (c.t_max - c.t_min) + 0.5 * (k.t_max - k.t_min) + 0.3;
      if (radial < config.duplicate_radius && axial < reach) {
        duplicate = true;
        break;
      }
    }
    if (!duplicate) kept.push_back(c);
  }
  return kept;
}

}  // namespace bievr
