// SPDX-License-Identifier: BSD-3-Clause
//
// Per-point (k-NN) plane model.
//
// The voxel map represents the target by a *patch* per voxel: a plane fitted to
// the points inside one 0.25 m cell, sampled through a height image with 2.5 cm
// pixels. That is what makes the estimate accurate where the patch is dense, and
// it is also the reason a *single scan* trails GICP by 0.65-2.4 mm: on a sparse
// scan most points fall into a voxel whose 5-10 points are a poor plane, and the
// pixel of the height image is not resolved, so those points end up in the coarse
// fallback. GICP instead fits a plane to the k nearest *points* of the target
// around each correspondence, which is better conditioned exactly there.
//
// This class is that model, built as an add-on rather than a replacement:
//
//   * the target cloud is thinned (voxel centroids, `thin_leaf`) and indexed in a
//     KD-tree, so a lookup is a real nearest-neighbour query, not a cell scan;
//   * the plane of an index point is the total-least-squares plane through its
//     own k nearest neighbours (centroid + smallest eigenvector), computed
//     **lazily and cached per index point**, so the eigen decomposition happens
//     once per target point per alignment, not once per query;
//   * a neighbourhood is accepted only if it is planar by the same criterion the
//     voxel map uses (`sqrt(lambda0 / lambda2) <= max_planarity`), so "a plane"
//     means the same thing in both models; a trunk, a bush or a scan ring is
//     rejected here exactly as it is there.
//
// The solver caches the matched index point per source point (and refreshes it
// when the point has moved more than `refresh_distance`), so the cost per
// iteration is a distance check, not a tree query.

#ifndef PCL_BIEVR_BIEVR_POINT_PLANE_H_
#define PCL_BIEVR_BIEVR_POINT_PLANE_H_

#include <cstdint>
#include <atomic>
#include <memory>
#include <vector>

#include "pcl_bievr/bievr_common.h"

namespace bievr {

struct PointPlaneConfig {
  /// Thinning leaf of the indexed cloud [m]; <= 0 keeps every point. 0.15 m
  /// gives ~0.45 m neighbourhoods with k = 12, which is the support GICP uses,
  /// while cutting the tree by 3-6x.
  double thin_leaf = 0.15;
  /// Neighbours used by the plane fit.
  int k = 12;
  /// Radius the k neighbours must lie within [m]; a sparse target cannot fill k
  /// inside this radius, and the plane is then rejected rather than fitted to
  /// far-away points.
  double max_radius = 0.6;
  /// Planarity gate sqrt(l0 / l2), the same criterion as the voxel map's
  /// planarity_threshold but *much* stricter by default. Measured on the park
  /// (foliage): 0.15 admits leaf clusters as planes and costs 4x accuracy
  /// (2.25 -> 8.26 mm), 0.05 already fixes most of it (1.83 mm) and 0.02 is the
  /// measured best on every structured scene too.
  double max_planarity = 0.02;
  /// Absolute thickness gate [m]: sqrt(lambda0) is the RMS distance of the
  /// neighbourhood from its own plane. The *ratio* gate alone accepts a tilted
  /// fit through two surfaces (a leaf cluster, a wall/ground corner): lambda2
  /// grows with the neighbourhood, so the ratio stays small while the plane is
  /// metres away from the actual surface. This gate is what separates a surface
  /// from a cloud of points that happens to be flat-ish. 0 disables it.
  double max_thickness = 0.03;
  /// Minimum *extent* in the plane: sqrt(lambda1 / lambda2). Without it a 1-D
  /// neighbourhood (a scan ring, a pole, a rope) passes both gates above - two of
  /// its eigenvalues are zero, so it is "perfectly planar and perfectly thin".
  /// This is the same test as VoxelMapConfig::min_inplane_ratio, which the voxel
  /// map needs for the same reason.
  double min_extent_ratio = 0.05;
  /// Minimum neighbours before a plane is attempted (k is the target).
  int min_neighbors = 6;
  /// A query point must have a target point within this distance [m].
  double max_distance = 0.5;
};

class PointPlaneIndex {
 public:
  PointPlaneIndex() = default;

  /// Builds the index over `points` (a copy of the thinned cloud is kept).
  void build(const Matrix3X& points, const PointPlaneConfig& config);

  bool empty() const { return tree_.empty(); }
  size_t size() const { return points_.cols() == 0 ? 0u : static_cast<size_t>(points_.cols()); }

  /// Nearest target point to `p` within `config.max_distance`. On success fills
  /// the plane of that target point: its k-NN centroid and unit normal.
  bool planeAt(const Vector3d& p, Vector3d* centroid, Vector3d* normal) const;

  /// The plane of index point `id` (fitted lazily, cached). Returns false when
  /// the neighbourhood is not planar or too sparse.
  ///
  /// Safe to call from several threads at once: a slot is claimed before it is
  /// fitted, the fit is published once, and every writer of a given slot would
  /// produce the same values anyway. The cache is what makes an index reusable
  /// across frames (scan-to-map) cheap: a target point that was fitted once is
  /// never fitted again, whichever source cloud asks for it next.
  bool planeOf(int64_t id, Vector3d* centroid, Vector3d* normal) const;

  /// Number of index points whose plane has been computed and accepted (a cheap
  /// diagnostic: it says how much of the target is usable as a k-NN plane).
  int numPlanesComputed() const;
  int numPlanesValid() const;

  double buildMs() const { return build_ms_; }
  double thinMs() const { return thin_ms_; }
  const PointPlaneConfig& config() const { return config_; }

 private:
  /// Fits the plane of index point `id` without touching the cache.
  bool fitPlane(int64_t id, Vector3d* centroid, Vector3d* normal) const;

  /// Cache slot states. Claiming a slot goes 0 -> 1 (computing) -> 2/3 (done);
  /// the atomic is what lets several threads query one index concurrently.
  enum : uint8_t { kUnresolved = 0, kComputing = 1, kValid = 2, kRejected = 3 };

  PointPlaneConfig config_;
  Matrix3X points_;
  NearestNeighborIndex tree_;
  mutable std::vector<Vector3d> centroid_;
  mutable std::vector<Vector3d> normal_;
  mutable std::unique_ptr<std::atomic<uint8_t>[]> state_;
  mutable size_t state_size_ = 0;
  mutable std::atomic<int> valid_count_{0};
  double build_ms_ = 0.0;
  double thin_ms_ = 0.0;
};

/// Voxel-centroid thinning (deterministic: cells are emitted in sorted order).
/// Shared with the pipeline, which uses it for the metrics and the index.
Matrix3X thinByVoxelCentroid(const Matrix3X& points, double leaf);

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_POINT_PLANE_H_
