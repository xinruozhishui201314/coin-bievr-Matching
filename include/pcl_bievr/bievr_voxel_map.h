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
  Eigen::MatrixXf bump_smoothed;  ///< Gaussian smoothed bump image (residual target)
  Eigen::MatrixXf weights;        ///< per pixel accumulated weight, 0 = invalid
  Eigen::MatrixXf intensity_img;       ///< mean intensity per pixel
  Eigen::MatrixXf intensity_smoothed;  ///< Gaussian smoothed intensity image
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

  struct Entry {
    Voxel voxel;
    std::list<uint64_t>::iterator lru_it;
  };

  // COIN-BIEVR pipeline, in the order integrate() invokes it.
  bool updateNormal(Voxel& voxel);
  bool updateBumpImage(const std::vector<MapPoint>& points, Voxel& voxel, bool normal_change);
  ImageBounds computeImageSize(const Voxel& voxel, const Vector3d& reference_point) const;
  void reprojectImage(Voxel& voxel, const ImageBounds& bounds, Eigen::MatrixXi& changed);
  void writePoints(const std::vector<MapPoint>& points, Voxel& voxel, Eigen::MatrixXi& changed);
  void dilateMask(const Eigen::MatrixXi& changed, const Eigen::MatrixXf& weights,
                  Eigen::MatrixXi& changed_dilated) const;
  void maskedGaussianSmooth(const Eigen::MatrixXf& image, const Eigen::MatrixXf& mask,
                            const Eigen::MatrixXi& changed, Eigen::MatrixXf& image_smooth) const;
  void computeScore(Voxel& voxel) const;
  void computeIntensityStructure(Voxel& voxel) const;
  Vector3d voxelOrigin(const Vector3d& point) const;

  VoxelMapConfig config_;
  double inv_voxel_size_ = 2.0;
  double inv_px_size_ = 20.0;
  double normal_tolerance_rad_ = 3.0 * M_PI / 180.0;
  Eigen::MatrixXd corner_offsets_;
  Eigen::MatrixXf gauss_kernel_;
  std::vector<Eigen::Vector3d> neighbor_offsets_;
  std::unordered_map<uint64_t, Entry> entries_;
  std::list<uint64_t> lru_;
  size_t num_observed_ = 0;
};

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_VOXEL_MAP_H_
