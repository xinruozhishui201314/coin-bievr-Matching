// SPDX-License-Identifier: BSD-3-Clause
//
// Bump-image / intensity-image voxel map, a port of COIN-BIEVR's
// `coin_bievr::COINBIEVRMap` (BIEVR-LIO's oriented height image + COIN's
// intensity layer) to a self-contained, PCL independent, batch-buildable map.
//
// Each voxel of side `voxel_size` stores, in a plane-aligned image frame:
//   * a "bump image": the signed surface height along the voxel normal at
//     `pixel_size` resolution (BIEVR's oriented height image),
//   * an "intensity image": the mean intensity of the returns that fell into
//     each pixel (COIN's intensity layer).
// Plane and image frame come from a PCA over all points accumulated in the
// voxel; when the normal of an already observed voxel drifts by more than
// `normal_tolerance_deg` the old image is reprojected into the new frame
// instead of being thrown away, so incremental mapping stays consistent.
//
// Differences to the reference implementation are documented in
// docs/REVIEW.md; they are all defensive (bounds checks, a separate intensity
// validity mask, a planarity test) and do not change the residual model.

#ifndef PCL_BIEVR_BIEVR_VOXEL_MAP_H_
#define PCL_BIEVR_BIEVR_VOXEL_MAP_H_

#include <cstdint>
#include <memory>
#include <list>
#include <unordered_map>
#include <vector>

#include "pcl_bievr/bievr_common.h"

namespace bievr {

/// One point as carried through the map update: xyz, the range-derived update
/// weight (row 3) and the (already normalised) intensity (row 4, < 0 = unknown).
using MapPoint = Eigen::Matrix<double, 5, 1>;

/// One voxel of the BIEVR map.
struct Voxel {
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  bool observed = false;
  /// True when the PCA plane fit is confident enough to be used as a surface
  /// patch (see VoxelMapConfig::use_planarity_check). Non planar voxels are
  /// still stored, but the solver skips their correspondences.
  bool planar = false;

  /// image frame <- world, i.e. p_image = T_C_W * p_world; columns x, y run
  /// along the image axes, z along the plane normal.
  Isometry3d T_C_W = Isometry3d::Identity();
  /// image axes frame <- world (rotation only), image origin at the plane
  /// centroid: p_world = T_O_W^-1 * (u, v, z).
  Isometry3d T_O_W = Isometry3d::Identity();

  Eigen::MatrixXf bump_img;       ///< mean height per pixel [m]
  /// Gaussian smoothed bump image (the residual target). Defined where `weights`
  /// is positive - which is exactly where the samplers can read it, because they
  /// all gate the stencil on the same mask. Masked-out entries are 0.
  Eigen::MatrixXf bump_smoothed;
  Eigen::MatrixXf weights;        ///< per pixel accumulated weight, 0 = invalid
  Eigen::MatrixXf intensity_img;       ///< mean intensity per pixel
  /// Smoothed intensity image; defined where `intensity_weights` is positive, 0
  /// elsewhere (same contract as bump_smoothed).
  Eigen::MatrixXf intensity_smoothed;
  Eigen::MatrixXf intensity_weights;   ///< intensity validity/weight, 0 = invalid

  /// S = sum over pixels of g g^T with g the intensity gradient; a measure of how
  /// much photometric information the patch offers in each in-plane direction.
  Matrix2d intensity_structure = Matrix2d::Zero();

  /// PCA of the points in the voxel: ascending eigenvalues and the matching
  /// orthonormal axes (columns). Kept for *every* observed voxel, also the ones
  /// that fail the planarity test, because a 1-D distribution (a tree trunk, a
  /// pole, a scan line on a curved surface) is a perfectly good
  /// point-to-*line* constraint - which is the only geometric information an
  /// unstructured scene offers (see SolverConfig::line_weight).
  Vector3d pca_eigenvalues = Vector3d::Zero();
  Matrix3d pca_axes = Matrix3d::Identity();

  Vector3d sum = Vector3d::Zero();
  Matrix3d outer_sum = Matrix3d::Zero();
  size_t num_points = 0;
  double mean_img_dist = 0.0;
  uint32_t version = 0;

  /// Points accumulated while the voxel has no plane yet.
  std::vector<MapPoint> pending_points;

  Vector3d centroid() const {
    if (num_points == 0) return Vector3d::Zero();
    return sum / static_cast<double>(num_points);
  }
  /// Voxel normal in world coordinates (z axis of the image frame).
  Vector3d normal() const { return T_O_W.linear().row(2).transpose(); }
};

struct VoxelMapConfig {
  double voxel_size = 0.5;  ///< voxel side length [m]
  double pixel_size = 0.05; ///< bump/intensity pixel size [m]
  int min_points_per_voxel = 4;  ///< BIEVR uses 4 (kNMinValid)
  size_t max_voxels = 4000000;   ///< LRU eviction beyond this
  /// Worker threads for integrate(); 0 = std::thread::hardware_concurrency().
  /// The per-voxel work is independent, so the result never depends on it.
  int max_threads = 0;
  bool smooth = true;            ///< Gaussian smooth the bump image
  int smooth_radius = 1;         ///< kernel radius in pixels (COIN-BIEVR: 1)
  bool use_intensity = true;
  bool smooth_intensity = true;
  /// Weight each point by min(0.5, 1/range). Only used when ranges are supplied.
  bool weight_by_range = false;
  double normal_tolerance_deg = 3.0;
  /// Reject voxels whose PCA fit is not a usable surface patch.
  bool use_planarity_check = true;
  /// A voxel is planar when lambda0 < planarity_threshold * lambda1 (the points
  /// are thin along the normal), where the lambdas are the ascending
  /// eigenvalues of the point covariance.
  double planarity_threshold = 0.15;
  /// ... and the in-plane spread must be two dimensional: lambda1 must be larger
  /// than this fraction of lambda2. Without this test a voxel that only one
  /// LiDAR ring crosses contains *collinear* points, for which the smallest
  /// eigenvector (the "normal") is arbitrary - the patch is a line, not a plane.
  /// Such voxels produce meaningless residuals, so they are dropped.
  double min_inplane_ratio = 0.02;
  /// Minimum number of valid pixels for a voxel score (BIEVR: 5).
  int min_pixels_for_score = 5;
  /// Compute the photometric structure tensor (only needed for diagnostics /
  /// informed sampling; off by default to keep map updates cheap).
  bool compute_intensity_structure = false;
  /// The map is built once and then only read (PreparedMap / scan-to-map). Such a
  /// map never needs the two pieces of state that exist for *incremental*
  /// updates:
  ///   * the LRU list (one heap node per voxel), which exists only to evict the
  ///     least recently used voxel when max_voxels is exceeded - meaningless for
  ///     a map that will not be integrated again, and in a batch build the list is
  ///     pure allocation traffic;
  ///   * `Voxel::pending_points` (the returns buffered for a voxel that has not
  ///     gathered min_points_per_voxel yet), which only matters if a later
  ///     integrate() can make that voxel observable.
  /// A group of returns that cannot reach min_points_per_voxel in one call also
  /// skips its voxel entirely (it could never become observable).
  ///
  /// Setting it skips both. Results are unchanged for a build-then-query map,
  /// because neither piece of state is ever read by the solver (the pose, the
  /// residuals and every diagnostic are bit-identical; ~30 % of the map-build
  /// time on a single scan is bookkeeping of this kind). It also disables the
  /// max_voxels eviction, which is by definition a no-op on a map whose LRU list
  /// is the reason eviction has an order in the first place.
  ///
  /// Consequence, and the reason this is a flag rather than always-on: a
  /// batch-only map is meant to be integrated *once*. Calling integrate() again
  /// still works for voxels that already exist, but a group skipped this way was
  /// never buffered, so it cannot be completed by a later call.
  bool batch_only = false;
};

/// The BIEVR / COIN-BIEVR voxel map.
///
/// Usage:
/// \code
///   bievr::VoxelMapConfig cfg;      // 0.5 m voxels, 0.05 m pixels
///   bievr::VoxelMap map(cfg);
///   map.integrate(points, &intensities);   // build from a target cloud
///   ...                                    // or keep integrating new scans
/// \endcode
class VoxelMap {
 public:
  explicit VoxelMap(const VoxelMapConfig& config);

  // ---------------------------------------------------------------- insertion
  /// Integrates a cloud into the map (build or incremental update).
  /// `intensities`, if given, must have one entry per point; negative values
  /// mark "unknown intensity" (the pixel keeps its previous value).
  /// `ranges`, if given, are used for the optional range-based pixel weighting.
  /// Returns false when the cloud is empty.
  bool integrate(const Matrix3X& points, const std::vector<double>* intensities = nullptr,
                 const std::vector<double>* ranges = nullptr);

  void clear();

  // ------------------------------------------------------------------ queries
  double voxelSize() const { return config_.voxel_size; }
  double pixelSize() const { return config_.pixel_size; }
  double invPixelSize() const { return inv_px_size_; }
  double invVoxelSize() const { return inv_voxel_size_; }
  const VoxelMapConfig& config() const { return config_; }

  uint64_t hashOf(const Vector3d& point) const {
    return hashVoxel(voxelIndex(point, inv_voxel_size_));
  }
  Eigen::Vector3i indexOf(const Vector3d& point) const {
    return voxelIndex(point, inv_voxel_size_);
  }

  /// Observed voxel at the hash, or nullptr.
  const Voxel* voxel(uint64_t hash) const;
  /// Voxel containing the point (only if observed), else nullptr.
  const Voxel* voxelAt(const Vector3d& point) const;
  /// BIEVR's fallback: among the voxel containing the point and its 6 face
  /// neighbours, the observed voxel whose centroid is closest to `point`.
  const Voxel* nearestObservedVoxel(const Vector3d& point) const;

  // --------------------------------------------------- flat lookup (hot path)
  /// A flat, cache-friendly index over the observed voxels: an open-addressed
  /// table from voxel hash to `Voxel*`, built lazily on the first query and
  /// invalidated by integrate()/clear().
  ///
  /// Why: the solver queries the map once (up to 8 times, through the 7-neighbour
  /// fallback) per source point per linearisation - 40 k x 8 x 20 queries per
  /// alignment. `std::unordered_map<uint64_t, Entry>` costs ~40-60 ns per probe
  /// there, which measured as 40 % of the per-point cost of the solve
  /// (docs/REVIEW.md 12). The same information in an open-addressed table costs
  /// ~5-10 ns per probe. The lookup semantics are identical to voxelAt() /
  /// nearestObservedVoxel() (same candidate set, same tie-breaking), so the
  /// solver's results do not change - this is a pure data-structure change.
  struct QueryIndex {
    std::vector<uint64_t> keys;              ///< per slot, the voxel hash
    std::vector<const Voxel*> voxels;        ///< per slot, the voxel (nullptr = free)
    std::vector<int32_t> slots;
    uint64_t mask = 0;
    size_t size_bytes() const {
      return keys.capacity() * sizeof(uint64_t) + voxels.capacity() * sizeof(const Voxel*) +
             slots.capacity() * sizeof(int32_t);
    }
  };

  /// Returns the flat index. integrate() builds it eagerly; the lazy path here
  /// only covers maps that were never integrated (it is not thread safe).
  const QueryIndex& queryIndex() const;
  /// Same results as voxelAt() / nearestObservedVoxel(), through the flat index.
  const Voxel* voxelAtFast(const Vector3d& point) const;
  const Voxel* nearestObservedVoxelFast(const Vector3d& point) const;

  // ------------------------------------------- seven-voxel fallback (hot path)
  /// BIEVR's fallback asks for the observed voxel with the closest centroid
  /// among the cell that contains the point and its six face neighbours. That is
  /// seven hash probes and up to seven dereferences of the (large) Voxel struct
  /// per source point per iteration, and it is the single most expensive lookup
  /// in the solver. The candidate *set* of a cell depends only on the cell, so
  /// it is precomputed once: one probe then yields the whole list, in probe
  /// order, with the centroids inline (no Voxel dereference to compare them).
  struct NeighborNode {
    const Voxel* voxel = nullptr;
    Vector3d centroid = Vector3d::Zero();
    /// 0 = the voxel of the cell itself, 1..6 = neighbor_offsets_ order. The
    /// list is stored in this order, so the first minimum reproduces the
    /// reference tie-breaking exactly.
    uint8_t rank = 0;
  };
  struct NeighborIndex {
    std::vector<uint64_t> keys;       ///< per slot, the cell hash
    std::vector<int32_t> cell_of_slot; ///< per slot, cell id + 1 (0 = free)
    std::vector<int32_t> cell_begin;  ///< per cell, first node
    std::vector<int32_t> cell_count;  ///< per cell, number of nodes
    std::vector<NeighborNode> nodes;  ///< the candidates, grouped by cell
    uint64_t mask = 0;
    size_t size_bytes() const {
      return keys.capacity() * sizeof(uint64_t) + cell_of_slot.capacity() * sizeof(int32_t) +
             cell_begin.capacity() * sizeof(int32_t) + cell_count.capacity() * sizeof(int32_t) +
             nodes.capacity() * sizeof(NeighborNode);
    }
  };

  /// Returns the fallback candidate index (built eagerly by integrate(); see
  /// queryIndex() on the lazy path).
  const NeighborIndex& neighborIndex() const;
  /// `voxelAtFast(point) ? nearestObservedVoxelFast(point) : nullptr` - exactly
  /// that result, with a single probe instead of up to eight.
  const Voxel* resolveFast(const Vector3d& point) const;

  /// Builds the two query accelerators up front instead of on the first lookup.
  ///
  /// They are built lazily, which is fine for a map that is queried by one
  /// thread - but the solver queries a map from all of its workers in the very
  /// first iteration, so two threads could build (or read) a half-built index at
  /// once. That is a data race, and on a sparse scene (where most points fall
  /// back to the nearest observed voxel) it was visible as a *pose* that changed
  /// from run to run. Call this once after the last integrate(), before the map
  /// is shared.
  void buildQueryIndexes() const;

  /// Drops the images that only the incremental integrator writes: the raw bump
  /// image and the raw intensity image (with their pixel weights, which are
  /// accumulated counts - they are only ever *tested* for > 0 after the build).
  /// What the solver reads (bump_smoothed, weights, intensity_smoothed,
  /// intensity_weights) stays untouched, so residuals, scores and poses are
  /// unchanged; the per-voxel footprint drops from six images to four, i.e. from
  /// 96 kB to 64 kB at the 64x64 maximum, and a multi-scan submap keeps tens of
  /// thousands of voxels in a cache-hostile 100+ MB working set before this call.
  ///
  /// Only valid for a map that will not be integrated again: integrate() needs
  /// both images to accumulate into them. PreparedMap (the map reuse path) calls
  /// it once per level and is immutable afterwards; a plain VoxelMap that is fed
  /// incrementally must not call it.
  void releaseBuildImages();

  /// Number of allocated voxels (observed or not) and of observed ones.
  size_t numVoxels() const { return entries_.size(); }
  size_t numObservedVoxels() const { return num_observed_; }

  /// Center of the voxel cell containing `point`.
  Vector3d cellCenter(const Vector3d& point) const {
    const Eigen::Vector3i idx = indexOf(point);
    return (idx.cast<double>().array() + 0.5) * config_.voxel_size;
  }

  /// Iterate over all observed voxels (for diagnostics / export).
  template <typename Fn>
  void forEachObservedVoxel(Fn&& fn) const {
    for (const auto& kv : entries_) {
      if (kv.second.voxel.observed) fn(kv.first, kv.second.voxel);
    }
  }

  const std::vector<Eigen::Vector3d>& neighborOffsets() const { return neighbor_offsets_; }

 private:
  struct ImageBounds {
    int width = 0;
    int height = 0;
    double u_min = 0.0;
    double v_min = 0.0;
  };

  /// A per-pixel 0/1 flag plane, column major like the Eigen images it
  /// accompanies. This used to be an `Eigen::MatrixXi` allocated per voxel and
  /// per call (two of them, on a 13x13 patch, for every voxel of every level);
  /// a plain byte buffer that is resized in place keeps the allocations off the
  /// per-voxel path. The values are unchanged (0 or 1).
  struct ChangeMask {
    int rows = 0;
    int cols = 0;
    std::vector<uint8_t> data;  ///< size rows*cols, index = y + x*rows
    void reset(int r, int c, uint8_t value) {
      rows = r;
      cols = c;
      data.assign(static_cast<size_t>(r) * static_cast<size_t>(c), value);
    }
    uint8_t& at(int y, int x) {
      return data[static_cast<size_t>(y) + static_cast<size_t>(x) * static_cast<size_t>(rows)];
    }
    uint8_t at(int y, int x) const {
      return data[static_cast<size_t>(y) + static_cast<size_t>(x) * static_cast<size_t>(rows)];
    }
  };

  struct Entry {
    Voxel voxel;
    std::list<uint64_t>::iterator lru_it;
    /// Integer cell index of the voxel (the key of this entry), kept so that the
    /// fallback index can enumerate the six face neighbours without inverting the
    /// Morton hash.
    Eigen::Vector3i index = Eigen::Vector3i::Zero();
  };

  // COIN-BIEVR pipeline, in the order integrate() invokes it.
  bool updateNormal(Voxel& voxel);
  bool updateBumpImage(const std::vector<MapPoint>& points, Voxel& voxel, bool normal_change);
  ImageBounds computeImageSize(const Voxel& voxel, const Vector3d& reference_point) const;
  void reprojectImage(Voxel& voxel, const ImageBounds& bounds, ChangeMask& changed);
  void writePoints(const std::vector<MapPoint>& points, Voxel& voxel, ChangeMask& changed);
  void dilateMask(const ChangeMask& changed, const Eigen::MatrixXf& weights,
                  ChangeMask& changed_dilated) const;
  void maskedGaussianSmooth(const Eigen::MatrixXf& image, const Eigen::MatrixXf& mask,
                            const ChangeMask& changed, Eigen::MatrixXf& image_smooth) const;
  void computeScore(Voxel& voxel) const;
  void computeIntensityStructure(Voxel& voxel) const;
  Vector3d voxelOrigin(const Vector3d& point) const;
  void buildQueryIndex() const;
  void buildNeighborIndex() const;

  VoxelMapConfig config_;
  double inv_voxel_size_ = 2.0;
  double inv_px_size_ = 20.0;
  double normal_tolerance_rad_ = 3.0 * M_PI / 180.0;
  Eigen::MatrixXd corner_offsets_;
  Eigen::MatrixXf gauss_kernel_;
  std::vector<Eigen::Vector3d> neighbor_offsets_;
  mutable std::unique_ptr<QueryIndex> query_;
  mutable std::unique_ptr<NeighborIndex> neighbors_;
  std::unordered_map<uint64_t, Entry> entries_;
  std::list<uint64_t> lru_;
  size_t num_observed_ = 0;
};

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_VOXEL_MAP_H_
