// SPDX-License-Identifier: BSD-3-Clause
//
// Per-point (k-NN) plane model; see bievr_point_plane.h.

#include "pcl_bievr/bievr_point_plane.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <unordered_map>

namespace bievr {

namespace {

struct VoxelKey {
  int64_t x = 0, y = 0, z = 0;
  bool operator==(const VoxelKey& o) const { return x == o.x && y == o.y && z == o.z; }
};

struct VoxelHash {
  size_t operator()(const VoxelKey& k) const {
    uint64_t h = static_cast<uint64_t>(k.x) * 0x9E3779B97F4A7C15ull;
    h ^= static_cast<uint64_t>(k.y) * 0xC2B2AE3D27D4EB4Full + (h >> 31);
    h ^= static_cast<uint64_t>(k.z) * 0x165667B19E3779F9ull + (h >> 29);
    return static_cast<size_t>(h ^ (h >> 32));
  }
};

}  // namespace

Matrix3X thinByVoxelCentroid(const Matrix3X& points, double leaf) {
  if (leaf <= 0.0 || points.cols() == 0) return points;
  std::unordered_map<VoxelKey, std::pair<Vector3d, int>, VoxelHash> cells;
  cells.reserve(static_cast<size_t>(points.cols() / 2) + 16);
  for (Eigen::Index i = 0; i < points.cols(); ++i) {
    const Vector3d p = points.col(i);
    if (!p.allFinite()) continue;
    const VoxelKey key{static_cast<int64_t>(std::floor(p.x() / leaf)),
                       static_cast<int64_t>(std::floor(p.y() / leaf)),
                       static_cast<int64_t>(std::floor(p.z() / leaf))};
    auto it = cells.find(key);
    if (it == cells.end()) {
      cells.emplace(key, std::make_pair(p, 1));
    } else {
      it->second.first += p;
      ++it->second.second;
    }
  }
  // Deterministic output order, so a test can compare two builds bit for bit.
  std::vector<VoxelKey> keys;
  keys.reserve(cells.size());
  for (const auto& kv : cells) keys.push_back(kv.first);
  std::sort(keys.begin(), keys.end(), [](const VoxelKey& a, const VoxelKey& b) {
    if (a.x != b.x) return a.x < b.x;
    if (a.y != b.y) return a.y < b.y;
    return a.z < b.z;
  });
  Matrix3X out(3, static_cast<Eigen::Index>(keys.size()));
  for (size_t i = 0; i < keys.size(); ++i) {
    const auto& entry = cells.find(keys[i])->second;
    out.col(static_cast<Eigen::Index>(i)) = entry.first / static_cast<double>(entry.second);
  }
  return out;
}

void PointPlaneIndex::build(const Matrix3X& points, const PointPlaneConfig& config) {
  config_ = config;
  const auto t0 = std::chrono::steady_clock::now();
  points_ = thinByVoxelCentroid(points, config_.thin_leaf);
  const auto t1 = std::chrono::steady_clock::now();
  tree_.build(points_, 16);
  const auto t2 = std::chrono::steady_clock::now();
  thin_ms_ = std::chrono::duration<double, std::milli>(t1 - t0).count();
  build_ms_ = std::chrono::duration<double, std::milli>(t2 - t1).count();
  const size_t n = static_cast<size_t>(points_.cols());
  centroid_.assign(n, Vector3d::Zero());
  normal_.assign(n, Vector3d::UnitZ());
  state_ = std::make_unique<std::atomic<uint8_t>[]>(n);
  state_size_ = n;
  for (size_t i = 0; i < n; ++i) state_[i].store(kUnresolved, std::memory_order_relaxed);
  valid_count_.store(0, std::memory_order_relaxed);
}

bool PointPlaneIndex::planeOf(int64_t id, Vector3d* centroid, Vector3d* normal) const {
  if (id < 0 || static_cast<size_t>(id) >= state_size_) return false;
  const size_t idx = static_cast<size_t>(id);
  uint8_t state = state_[idx].load(std::memory_order_acquire);
  if (state == kUnresolved) {
    // Claim the slot; the loser of the race waits for the winner instead of
    // fitting the same neighbourhood twice. A fit is a few microseconds, so a
    // short spin beats a lock (this path runs once per index point ever).
    uint8_t expected = kUnresolved;
    if (state_[idx].compare_exchange_strong(expected, kComputing, std::memory_order_acq_rel)) {
      Vector3d fitted_centroid = Vector3d::Zero();
      Vector3d fitted_normal = Vector3d::UnitZ();
      const bool ok = fitPlane(id, &fitted_centroid, &fitted_normal);
      if (ok) {
        centroid_[idx] = fitted_centroid;
        normal_[idx] = fitted_normal;
      }
      state = ok ? kValid : kRejected;
      // Publish the payload before the state: a reader that sees kValid has
      // already seen the plane (release/acquire pair).
      state_[idx].store(state, std::memory_order_release);
      if (ok) valid_count_.fetch_add(1, std::memory_order_relaxed);
    } else {
      state = expected;  // lost the race: someone else is fitting this slot
    }
  }
  // A slot that is being fitted must be *waited for*, never reported as "no
  // plane": the query is part of a per-point decision, so answering differently
  // depending on the schedule makes the estimate depend on the thread timing.
  while (state == kComputing) state = state_[idx].load(std::memory_order_acquire);
  if (state != kValid) return false;
  *centroid = centroid_[idx];
  *normal = normal_[idx];
  return true;
}

bool PointPlaneIndex::fitPlane(int64_t id, Vector3d* centroid, Vector3d* normal) const {
  // Total-least-squares plane through the k nearest target points of this
  // target point: the centroid and the normal of the smallest eigenvector.
  const int64_t cap = 32;
  int64_t ids[cap];
  double sq[cap];
  const int k = std::max(3, std::min<int>(config_.k, cap));
  const size_t found = tree_.nearestK(points_.col(id), k, config_.max_radius, ids, sq);
  if (static_cast<int>(found) < std::max(3, config_.min_neighbors)) return false;
  Vector3d mean = Vector3d::Zero();
  for (size_t i = 0; i < found; ++i) mean += points_.col(ids[i]);
  mean /= static_cast<double>(found);
  Matrix3d cov = Matrix3d::Zero();
  for (size_t i = 0; i < found; ++i) {
    const Vector3d d = points_.col(ids[i]) - mean;
    cov.noalias() += d * d.transpose();
  }
  cov /= static_cast<double>(found);
  Eigen::SelfAdjointEigenSolver<Matrix3d> eig(cov);
  if (eig.info() != Eigen::Success) return false;
  const Vector3d values = eig.eigenvalues();
  const double l0 = std::max(0.0, values(0));
  const double l2 = std::max(1e-12, values(2));
  // Same planarity criterion as the voxel map: the smallest eigenvalue is small
  // *relative to the largest*. A 1-D neighbourhood (scan ring, trunk) fails this
  // test and is left to the unstructured fallback.
  const double thickness = std::sqrt(l0);
  const double extent = std::sqrt(std::max(0.0, values(1)) / l2);
  if (std::sqrt(l0 / l2) > config_.max_planarity || l2 <= 1e-8 ||
      extent < config_.min_extent_ratio ||
      (config_.max_thickness > 0.0 && thickness > config_.max_thickness)) {
    return false;
  }
  *centroid = mean;
  *normal = eig.eigenvectors().col(0).normalized();
  return true;
}

bool PointPlaneIndex::planeAt(const Vector3d& p, Vector3d* centroid, Vector3d* normal) const {
  if (tree_.empty()) return false;
  double sq = 0.0;
  Eigen::Index id = -1;
  if (!tree_.nearest(p, sq, id, config_.max_distance)) return false;
  return planeOf(static_cast<int64_t>(id), centroid, normal);
}

int PointPlaneIndex::numPlanesComputed() const {
  int n = 0;
  for (size_t i = 0; i < state_size_; ++i) {
    if (state_[i].load(std::memory_order_relaxed) != kUnresolved) ++n;
  }
  return n;
}

int PointPlaneIndex::numPlanesValid() const {
  return valid_count_.load(std::memory_order_relaxed);
}

}  // namespace bievr
