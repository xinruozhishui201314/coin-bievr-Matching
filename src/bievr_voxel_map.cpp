// SPDX-License-Identifier: BSD-3-Clause
//
// Port of COIN-BIEVR's coin_bievr_map.cpp. The numerical pipeline (PCA plane,
// oriented height image, masked Gaussian smoothing, score) follows the
// reference implementation; every place where the reference could write out of
// bounds or divide by zero is guarded here (see docs/REVIEW.md).

#include "pcl_bievr/bievr_voxel_map.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <thread>
#include <unordered_map>
#include <numeric>
#include <tuple>

namespace bievr {

VoxelMap::VoxelMap(const VoxelMapConfig& config) : config_(config) {
  config_.voxel_size = std::max(config_.voxel_size, 1e-3);
  config_.pixel_size = std::max(config_.pixel_size, 1e-4);
  config_.min_points_per_voxel = std::max(config_.min_points_per_voxel, 3);
  config_.smooth_radius = std::max(config_.smooth_radius, 1);

  // 8 corners of the voxel, used to size the image that has to cover the voxel.
  corner_offsets_ = Eigen::MatrixXd(3, 8);
  int count = 0;
  for (int dx : {0, 1}) {
    for (int dy : {0, 1}) {
      for (int dz : {0, 1}) {
        corner_offsets_.col(count++) = Vector3d(dx, dy, dz);
      }
    }
  }
  corner_offsets_ *= config_.voxel_size;

  // 7-connected neighbourhood used by nearestObservedVoxel (self + 6 faces).
  neighbor_offsets_.clear();
  neighbor_offsets_.push_back(Vector3d::Zero());
  for (int axis = 0; axis < 3; ++axis) {
    for (double sign : {1.0, -1.0}) {
      Vector3d offset = Vector3d::Zero();
      offset(axis) = sign * config_.voxel_size;
      neighbor_offsets_.push_back(offset);
    }
  }

  gauss_kernel_ = buildGaussianKernel(config_.smooth_radius,
                                      sigmaFromRadius(config_.smooth_radius));
  normal_tolerance_rad_ = M_PI * config_.normal_tolerance_deg / 180.0;
  inv_voxel_size_ = 1.0 / config_.voxel_size;
  inv_px_size_ = 1.0 / config_.pixel_size;
}

void VoxelMap::releaseBuildImages() {
  for (auto& kv : entries_) {
    Voxel& voxel = kv.second.voxel;
    voxel.bump_img.resize(0, 0);
    voxel.intensity_img.resize(0, 0);
  }
}

void VoxelMap::clear() {
  query_.reset();
  neighbors_.reset();
  entries_.clear();
  lru_.clear();
  num_observed_ = 0;
}

bool VoxelMap::integrate(const Matrix3X& points, const std::vector<double>* intensities,
                         const std::vector<double>* ranges) {
  query_.reset();
  neighbors_.reset();  // the flat index is a snapshot of entries_
  const Eigen::Index n = points.cols();
  if (n == 0) return false;
  if (intensities != nullptr && static_cast<Eigen::Index>(intensities->size()) != n) {
    intensities = nullptr;  // defensive: mismatched channel, ignore it
  }
  if (config_.use_intensity && intensities == nullptr) {
    // No intensities available: run the geometric map only.
    config_.use_intensity = false;
  }

  // 1) hash each point and sort by (voxel hash, x) for a deterministic grouping
  std::vector<std::pair<uint64_t, MapPoint>> hashed;
  hashed.reserve(static_cast<size_t>(n));
  const bool have_ranges = (ranges != nullptr && static_cast<Eigen::Index>(ranges->size()) == n);
  for (Eigen::Index i = 0; i < n; ++i) {
    const Vector3d p = points.col(i);
    if (!p.allFinite()) continue;  // skip NaNs instead of poisoning the voxel
    MapPoint mp;
    mp.head<3>() = p;
    mp(3) = have_ranges ? (*ranges)[static_cast<size_t>(i)] : 1.0;
    mp(4) = (intensities != nullptr) ? (*intensities)[static_cast<size_t>(i)] : -1.0;
    if (!std::isfinite(mp(4))) mp(4) = -1.0;
    hashed.emplace_back(hashOf(p), mp);
  }
  if (hashed.empty()) return false;

  std::sort(hashed.begin(), hashed.end(), [](const auto& a, const auto& b) {
    if (a.first != b.first) return a.first < b.first;
    return a.second(0) < b.second(0);
  });

  // 2) allocate the voxels of every hash present in this cloud
  std::vector<size_t> group_start;
  std::vector<size_t> group_end;
  // A group that cannot reach min_points_per_voxel will not be observed at the end
  // of this call either. An incremental map still needs it: the returns are
  // buffered (pending_points) and a *later* integrate() can make it observable. A
  // batch-only map cannot - it is built once - and nothing reads an unobserved
  // voxel: both flat indexes are built from observed ones, the solver only ever
  // returns observed ones, and forEachObservedVoxel filters them. So for such a
  // map the voxel (and its hash-table node) is not created at all, which is most
  // of a diffuse cloud: half a million scattered outlier returns are half a
  // million one-point voxels nobody can see (measured: the hostile-cloud build in
  // docs/REVIEW.md 25).
  const size_t min_points = static_cast<size_t>(std::max(1, config_.min_points_per_voxel));
  for (size_t i = 0; i < hashed.size();) {
    size_t j = i + 1;
    while (j < hashed.size() && hashed[j].first == hashed[i].first) ++j;
    const uint64_t hash = hashed[i].first;
    auto it = entries_.find(hash);
    if (it == entries_.end() && config_.batch_only && (j - i) < min_points) {
      i = j;  // cannot become observable in a one-shot build: nobody can read it
      continue;
    }
    if (it == entries_.end()) {
      Entry fresh;
      fresh.lru_it = lru_.end();
      // Any point of the group yields this voxel's cell index (they all hash to
      // the same cell); the fallback index needs it to address the six face
      // neighbours without inverting the Morton hash.
      fresh.index = voxelIndex(hashed[i].second.head<3>(), inv_voxel_size_);
      it = entries_.emplace(hash, std::move(fresh)).first;
      if (config_.batch_only) {
        it->second.lru_it = lru_.end();
      } else {
        it->second.voxel.pending_points.reserve(8);
        lru_.push_front(hash);
        it->second.lru_it = lru_.begin();
      }
    } else if (!config_.batch_only) {
      // Move to the front of the LRU list (most recently used).
      lru_.splice(lru_.begin(), lru_, it->second.lru_it);
      it->second.lru_it = lru_.begin();
    }
    group_start.push_back(i);
    group_end.push_back(j);
    i = j;
  }

  // 3) per voxel: update the plane, then fold the points into the images.
  //    Voxels are independent here (step 2 already resolved the map structure),
  //    so this loop is chunked over a fixed number of slices and run in
  //    parallel: the result does not depend on the thread count, because every
  //    voxel is visited exactly once and in its own frame.
  const auto processGroups = [&](const size_t g_begin, const size_t g_end, size_t& observed_local) {
  std::vector<MapPoint> batch;
  for (size_t g = g_begin; g < g_end; ++g) {
    const uint64_t hash = hashed[group_start[g]].first;
    Entry& entry = entries_.at(hash);
    Voxel& v = entry.voxel;

    const size_t begin = group_start[g];
    const size_t end = group_end[g];
    batch.clear();
    batch.reserve(end - begin);
    for (size_t k = begin; k < end; ++k) {
      const MapPoint& mp = hashed[k].second;
      v.sum += mp.head<3>();
      v.outer_sum += mp.head<3>() * mp.head<3>().transpose();
      ++v.num_points;
      batch.push_back(mp);
    }

    const bool observed_before = v.observed;
    const bool normal_change = updateNormal(v);
    if (!observed_before && v.observed) ++observed_local;

    if (!observed_before && v.observed) {
      // The voxel just became observable: project the buffered points together
      // with this batch so that nothing is lost.
      batch.insert(batch.end(), v.pending_points.begin(), v.pending_points.end());
      v.pending_points.clear();
      v.pending_points.shrink_to_fit();
    } else if (!v.observed) {
      if (!config_.batch_only) {
        v.pending_points.insert(v.pending_points.end(), batch.begin(), batch.end());
      }
      continue;
    }

    if (!v.observed) {
      // Buffered but still no plane; nothing to project yet.
      batch.clear();
      continue;
    }
    updateBumpImage(batch, v, normal_change);
    batch.clear();
  }
  };

  {
    const size_t groups = group_start.size();
    int threads = (config_.max_threads > 0) ? config_.max_threads
                                           : static_cast<int>(std::thread::hardware_concurrency());
    if (threads <= 0) threads = 1;
    threads = std::min<int>(threads, 8);
    const size_t chunks = (groups >= 512) ? std::min<size_t>(static_cast<size_t>(threads), groups) : 1;
    if (chunks <= 1) {
      size_t observed_local = 0;
      processGroups(0, groups, observed_local);
      num_observed_ += observed_local;
    } else {
      std::vector<size_t> observed_local(chunks, 0);
      std::vector<std::thread> pool;
      pool.reserve(chunks);
      for (size_t c = 0; c < chunks; ++c) {
        const size_t begin = groups * c / chunks;
        const size_t end = groups * (c + 1) / chunks;
        pool.emplace_back([&, begin, end, c]() { processGroups(begin, end, observed_local[c]); });
      }
      for (std::thread& thread : pool) thread.join();
      for (const size_t count : observed_local) num_observed_ += count;
    }
  }

  // 4) LRU eviction (a batch-only map has no LRU order to evict in; see
  // VoxelMapConfig::batch_only)
  while (!config_.batch_only && entries_.size() > config_.max_voxels && !lru_.empty()) {
    const uint64_t victim = lru_.back();
    auto it = entries_.find(victim);
    if (it != entries_.end()) {
      if (it->second.voxel.observed) --num_observed_;
      entries_.erase(it);
    }
    lru_.pop_back();
  }

  // Materialise both flat lookup structures here, where the map is final and no
  // other thread can be reading it. The solver queries them from inside its
  // parallel point loop, so a lazily built index would race: two threads could
  // both see a null index, publish different tables, and a third could read a
  // half-built one. (That race is exactly what the API-facade determinism test
  // caught.)
  buildQueryIndex();
  buildNeighborIndex();
  return true;
}

bool VoxelMap::updateNormal(Voxel& v) {
  if (v.num_points < static_cast<size_t>(config_.min_points_per_voxel)) return false;

  const Vector3d mean = v.sum / static_cast<double>(v.num_points);
  Matrix3d cov = (v.outer_sum - v.sum * mean.transpose()) /
                 static_cast<double>(v.num_points - 1);
  cov = 0.5 * (cov + cov.transpose());  // numerical symmetry
  Eigen::SelfAdjointEigenSolver<Matrix3d> solver(cov);
  if (solver.info() != Eigen::Success) return false;
  const Vector3d eigenvalues = solver.eigenvalues();
  const Vector3d normal = solver.eigenvectors().col(0);
  v.pca_eigenvalues = eigenvalues;
  v.pca_axes = solver.eigenvectors();

  // Planarity: the points must lie in a thin *two dimensional* patch.
  //   lambda0 << lambda1  : the patch is thin along the normal
  //   lambda1 >> 0        : the patch is not a single line (see
  //                         VoxelMapConfig::min_inplane_ratio)
  if (config_.use_planarity_check) {
    const bool thin = eigenvalues(1) > 0.0 &&
                      eigenvalues(0) < config_.planarity_threshold * eigenvalues(1);
    const bool two_dimensional =
        eigenvalues(2) > 0.0 && eigenvalues(1) > config_.min_inplane_ratio * eigenvalues(2);
    v.planar = thin && two_dimensional;
  } else {
    v.planar = true;
  }

  bool update = false;
  if (v.observed) {
    const Vector3d prev_normal = v.normal();
    const double angle = std::acos(std::min(1.0, std::abs(prev_normal.dot(normal))));
    update = angle > normal_tolerance_rad_;
  } else {
    update = true;
  }

  if (update) {
    const Vector3d z_axis = normal;
    const Vector3d x_axis = z_axis.unitOrthogonal();
    const Vector3d y_axis = z_axis.cross(x_axis).normalized();
    Isometry3d T_W_O = Isometry3d::Identity();
    T_W_O.linear().col(0) = x_axis;
    T_W_O.linear().col(1) = y_axis;
    T_W_O.linear().col(2) = z_axis;
    T_W_O.translation() = mean;
    v.T_O_W = T_W_O.inverse();
  }

  if (!v.observed) {
    v.observed = true;
    // Note: `num_observed_` is counted by the caller, which runs this loop in
    // parallel over disjoint voxel sets (a shared counter here would race).
  }
  return update;
}

bool VoxelMap::updateBumpImage(const std::vector<MapPoint>& points, Voxel& v, bool normal_change) {
  if (!v.observed) return false;

  // Scratch planes reused across voxels (the per-voxel loop runs on several
  // threads, hence thread_local): resizing a byte buffer in place keeps two
  // heap allocations per voxel off the path.
  thread_local ChangeMask changed;
  thread_local ChangeMask changed_dilated;
  if (normal_change) {
    // The plane/frame changed: reproject the existing image into the new frame.
    const ImageBounds bounds = computeImageSize(v, points.empty() ? v.centroid() : points[0].head<3>());
    reprojectImage(v, bounds, changed);  // also resets T_C_W to the new frame
  } else {
    changed.reset(static_cast<int>(v.bump_img.rows()), static_cast<int>(v.bump_img.cols()), 0);
  }

  writePoints(points, v, changed);

  if (normal_change) {
    // Everything in a freshly reprojected image has to be smoothed.
    changed_dilated.reset(static_cast<int>(v.bump_img.rows()), static_cast<int>(v.bump_img.cols()), 1);
  } else {
    changed_dilated.reset(static_cast<int>(v.bump_img.rows()), static_cast<int>(v.bump_img.cols()), 0);
    dilateMask(changed, v.weights, changed_dilated);
  }

  if (config_.smooth) {
    maskedGaussianSmooth(v.bump_img, v.weights, changed_dilated, v.bump_smoothed);
  } else {
    v.bump_smoothed = v.bump_img;
  }

  if (config_.use_intensity) {
    if (config_.smooth_intensity) {
      maskedGaussianSmooth(v.intensity_img, v.intensity_weights, changed_dilated,
                           v.intensity_smoothed);
    } else {
      v.intensity_smoothed = v.intensity_img;
    }
    if (config_.compute_intensity_structure) computeIntensityStructure(v);
  }

  computeScore(v);
  ++v.version;
  return true;
}

VoxelMap::ImageBounds VoxelMap::computeImageSize(const Voxel& v,
                                                 const Vector3d& reference_point) const {
  const Vector3d origin = voxelOrigin(reference_point);
  const Eigen::MatrixXd corners = corner_offsets_.colwise() + origin;
  // Project the 8 voxel corners into the image frame, keeping x and y.
  Eigen::MatrixXd uv = v.T_O_W.linear().topRows<2>() * corners;
  uv.colwise() += v.T_O_W.translation().head<2>();

  ImageBounds bounds;
  const double u_min = uv.row(0).minCoeff();
  const double u_max = uv.row(0).maxCoeff();
  const double v_min = uv.row(1).minCoeff();
  const double v_max = uv.row(1).maxCoeff();
  // One pixel of margin on every side so that a point can never round onto the
  // image border (the reference implementation adds a single pixel in total).
  bounds.u_min = u_min - config_.pixel_size;
  bounds.v_min = v_min - config_.pixel_size;
  bounds.width = static_cast<int>(std::ceil((u_max - bounds.u_min) * inv_px_size_)) + 2;
  bounds.height = static_cast<int>(std::ceil((v_max - bounds.v_min) * inv_px_size_)) + 2;
  bounds.width = std::max(bounds.width, 3);
  bounds.height = std::max(bounds.height, 3);
  return bounds;
}

void VoxelMap::reprojectImage(Voxel& v, const ImageBounds& bounds, ChangeMask& changed) {
  const Eigen::MatrixXf bump_old = v.bump_img;
  const Eigen::MatrixXf weights_old = v.weights;
  const Eigen::MatrixXf intensity_old = v.intensity_img;
  const Eigen::MatrixXf intensity_weights_old = v.intensity_weights;
  const Isometry3d T_C_W_old = v.T_C_W;

  v.bump_img.setZero(bounds.height, bounds.width);
  v.bump_smoothed.setZero(bounds.height, bounds.width);
  v.weights.setZero(bounds.height, bounds.width);
  v.intensity_img.setZero(bounds.height, bounds.width);
  v.intensity_smoothed.setZero(bounds.height, bounds.width);
  v.intensity_weights.setZero(bounds.height, bounds.width);
  changed.reset(bounds.height, bounds.width, 0);

  // New image frame: origin at (u_min, v_min, 0), axes of the voxel plane frame.
  const Vector3d p_planar(bounds.u_min, bounds.v_min, 0.0);
  const Vector3d p_world = v.T_O_W.inverse() * p_planar;
  Isometry3d T_W_C = Isometry3d::Identity();
  T_W_C.linear() = v.T_O_W.linear().transpose();
  T_W_C.translation() = p_world;
  v.T_C_W = T_W_C.inverse();

  if (bump_old.size() == 0) return;  // nothing to carry over

  const Isometry3d T_C1_C0 = v.T_C_W * T_C_W_old.inverse();
  for (int i = 0; i < bump_old.rows(); ++i) {
    for (int j = 0; j < bump_old.cols(); ++j) {
      if (weights_old(i, j) <= 0.0f) continue;
      const Vector3d p_old(j * config_.pixel_size, i * config_.pixel_size, bump_old(i, j));
      const Vector3d p_new = T_C1_C0 * p_old;
      const int x = static_cast<int>(std::round(p_new.x() * inv_px_size_));
      const int y = static_cast<int>(std::round(p_new.y() * inv_px_size_));
      if (x < 0 || x >= v.bump_img.cols() || y < 0 || y >= v.bump_img.rows()) continue;
      v.bump_img(y, x) = static_cast<float>(p_new.z());
      v.weights(y, x) = weights_old(i, j);
      if (config_.use_intensity && intensity_weights_old.size() > 0 &&
          intensity_weights_old(i, j) > 0.0f) {
        v.intensity_img(y, x) = intensity_old(i, j);
        v.intensity_weights(y, x) = intensity_weights_old(i, j);
      }
      changed.at(y, x) = 1;
    }
  }
}

void VoxelMap::writePoints(const std::vector<MapPoint>& points, Voxel& v,
                           ChangeMask& changed) {
  for (const MapPoint& p : points) {
    const Vector3d p_img = v.T_C_W * p.head<3>();
    const int x = static_cast<int>(std::round(p_img.x() * inv_px_size_));
    const int y = static_cast<int>(std::round(p_img.y() * inv_px_size_));
    // Bounds check: the reference implementation indexes the image unchecked,
    // which can write out of bounds when a voxel already has a plane and a new
    // point projects just outside the stored image.
    if (x < 0 || x >= v.bump_img.cols() || y < 0 || y >= v.bump_img.rows()) continue;

    const double weight_new = (config_.weight_by_range && p(3) > 0.0)
                                  ? std::min(0.5, 1.0 / p(3))
                                  : 1.0;
    const double weight_old = v.weights(y, x);
    const double total = weight_old + weight_new;
    if (total <= 0.0) continue;
    v.bump_img(y, x) =
        static_cast<float>((v.bump_img(y, x) * weight_old + weight_new * p_img.z()) / total);
    v.weights(y, x) = static_cast<float>(total);

    if (config_.use_intensity && p(4) >= 0.0) {
      const double iw_old = v.intensity_weights(y, x);
      if (iw_old <= 0.0) {
        v.intensity_img(y, x) = static_cast<float>(p(4));
      } else {
        v.intensity_img(y, x) =
            static_cast<float>((v.intensity_img(y, x) * iw_old + weight_new * p(4)) /
                               (iw_old + weight_new));
      }
      v.intensity_weights(y, x) = static_cast<float>(iw_old + weight_new);
    }
    changed.at(y, x) = 1;
  }
}

void VoxelMap::dilateMask(const ChangeMask& changed, const Eigen::MatrixXf& weights,
                          ChangeMask& changed_dilated) const {
  for (int i = 0; i < changed.rows; ++i) {
    for (int j = 0; j < changed.cols; ++j) {
      if (changed.at(i, j) != 1) continue;
      for (int k = -1; k <= 1; ++k) {
        const int i_n = i + k;
        if (i_n < 0 || i_n >= changed.rows) continue;
        for (int l = -1; l <= 1; ++l) {
          const int j_n = j + l;
          if (j_n < 0 || j_n >= changed.cols) continue;
          if (weights(i_n, j_n) <= 0.0f) continue;
          changed_dilated.at(i_n, j_n) = 1;
        }
      }
    }
  }
}

void VoxelMap::maskedGaussianSmooth(const Eigen::MatrixXf& image, const Eigen::MatrixXf& mask,
                                    const ChangeMask& changed,
                                    Eigen::MatrixXf& image_smooth) const {
  const int rows = static_cast<int>(image.rows());
  const int cols = static_cast<int>(image.cols());
  if (rows <= 0 || cols <= 0) return;
  if (mask.rows() != image.rows() || mask.cols() != image.cols()) return;
  const int radius = static_cast<int>(gauss_kernel_.rows()) / 2;

  // Two facts make this cheap without changing a single value any consumer sees:
  //
  //  * The kernel is small (2r+1 = 3 or 5) and a voxel holds a handful of
  //    returns, so a 13x13 patch has ~10 valid pixels of ~170. The reference loop
  //    smoothed *every* changed pixel - including the ~160 masked-out ones, which
  //    cost (2r+1)^2 taps each to produce a value nobody can read.
  //  * The value of a masked-out pixel is unreadable by construction: every
  //    consumer (sampleMaskedBilinear / ...WithGradient, computeScore,
  //    computeIntensityStructure) gates on the same mask, so an interpolation can
  //    only ever touch pixels with mask > 0. Those pixels are the only ones whose
  //    smoothed value is defined; the rest is written as 0 (deterministic for
  //    diagnostics) and skipped.
  //
  // The remaining taps keep the reference accumulation order (ky ascending, then
  // kx ascending) and its double accumulation, so every readable value - and
  // therefore every residual, score and pose - is bit-identical. The bounds are
  // clamped once per pixel instead of four compares per tap, and the three images
  // are walked through row pointers.
  const Eigen::Index istride = image.rows();  // Eigen is column major
  const Eigen::Index mstride = mask.rows();
  const Eigen::Index kstride = gauss_kernel_.rows();
  const float* img = image.data();
  const float* msk = mask.data();
  const float* kern = gauss_kernel_.data();
  const Eigen::Index changed_stride = changed.rows;
  const uint8_t* chg = changed.data.data();
  float* out = image_smooth.data();
  const Eigen::Index ostride = image_smooth.rows();

  for (int x = 0; x < cols; ++x) {
    const int kx_begin = -std::min(radius, x);
    const int kx_end = std::min(radius, cols - 1 - x);
    for (int y = 0; y < rows; ++y) {
      const Eigen::Index base = static_cast<Eigen::Index>(y) + static_cast<Eigen::Index>(x) * istride;
      if (chg[static_cast<Eigen::Index>(y) + static_cast<Eigen::Index>(x) * changed_stride] != 1) continue;
      if (msk[base] <= 0.0f) {
        out[static_cast<Eigen::Index>(y) + static_cast<Eigen::Index>(x) * ostride] = 0.0f;
        continue;
      }
      const int ky_begin = -std::min(radius, y);
      const int ky_end = std::min(radius, rows - 1 - y);
      double weighted_sum = 0.0;
      double weight_sum = 0.0;
      const Eigen::Index col = static_cast<Eigen::Index>(x);
      const Eigen::Index base_msk = static_cast<Eigen::Index>(y) + col * mstride;
      for (int ky = ky_begin; ky <= ky_end; ++ky) {
        const float* krow = kern + static_cast<Eigen::Index>(ky + radius) * kstride;
        for (int kx = kx_begin; kx <= kx_end; ++kx) {
          const Eigen::Index ji = static_cast<Eigen::Index>(kx);
          if (msk[base_msk + static_cast<Eigen::Index>(ky) + ji * mstride] <= 0.0f) continue;
          const double w = krow[kx + radius];
          weighted_sum += img[base + static_cast<Eigen::Index>(ky) + ji * istride] * w;
          weight_sum += w;
        }
      }
      out[static_cast<Eigen::Index>(y) + col * ostride] =
          (weight_sum > 0.0) ? static_cast<float>(weighted_sum / weight_sum) : 0.0f;
    }
  }
}

void VoxelMap::computeScore(Voxel& v) const {
  int total = 0;
  double sum_abs = 0.0;
  for (int i = 0; i < v.bump_img.rows(); ++i) {
    for (int j = 0; j < v.bump_img.cols(); ++j) {
      if (v.weights(i, j) > 0.0f) {
        ++total;
        sum_abs += std::abs(static_cast<double>(v.bump_smoothed(i, j)));
      }
    }
  }
  v.mean_img_dist = (total >= config_.min_pixels_for_score && total > 0)
                        ? sum_abs / static_cast<double>(total)
                        : 0.0;
}

void VoxelMap::computeIntensityStructure(Voxel& v) const {
  const Eigen::MatrixXf& img = v.intensity_smoothed;
  const Eigen::MatrixXf& mask = v.intensity_weights;
  double gxx = 0.0, gyy = 0.0, gxy = 0.0;
  for (int i = 1; i + 1 < img.rows(); ++i) {
    for (int j = 1; j + 1 < img.cols(); ++j) {
      if (mask(i, j) <= 0.0f) continue;
      if (mask(i, j - 1) <= 0.0f || mask(i, j + 1) <= 0.0f) continue;
      if (mask(i - 1, j) <= 0.0f || mask(i + 1, j) <= 0.0f) continue;
      const double gx = img(i, j + 1) - img(i, j - 1);
      const double gy = img(i + 1, j) - img(i - 1, j);
      gxx += gx * gx;
      gyy += gy * gy;
      gxy += gx * gy;
    }
  }
  v.intensity_structure << gxx, gxy, gxy, gyy;
}

Vector3d VoxelMap::voxelOrigin(const Vector3d& point) const {
  const Eigen::Vector3i idx = indexOf(point);
  return idx.cast<double>() * config_.voxel_size;
}

const Voxel* VoxelMap::voxel(uint64_t hash) const {
  const auto it = entries_.find(hash);
  if (it == entries_.end() || !it->second.voxel.observed) return nullptr;
  return &it->second.voxel;
}

void VoxelMap::buildQueryIndex() const {
  auto index = std::make_unique<QueryIndex>();
  const size_t observed = std::max<size_t>(16, num_observed_);
  size_t capacity = 16;
  while (capacity < 2 * observed) capacity <<= 1;
  index->mask = capacity - 1;
  index->keys.assign(capacity, 0);
  index->voxels.assign(capacity, nullptr);
  for (const auto& entry : entries_) {
    if (!entry.second.voxel.observed) continue;
    uint64_t slot = mixHash(entry.first) & index->mask;
    while (index->voxels[slot] != nullptr) slot = (slot + 1) & index->mask;
    index->keys[slot] = entry.first;
    index->voxels[slot] = &entry.second.voxel;
  }
  query_ = std::move(index);
}

const VoxelMap::QueryIndex& VoxelMap::queryIndex() const {
  if (!query_) buildQueryIndex();
  return *query_;
}

const Voxel* VoxelMap::voxelAtFast(const Vector3d& point) const {
  const QueryIndex& index = queryIndex();
  if (index.voxels.empty()) return nullptr;
  const uint64_t key = hashOf(point);
  uint64_t slot = mixHash(key) & index.mask;
  while (true) {
    const Voxel* candidate = index.voxels[slot];
    if (candidate == nullptr) return nullptr;
    if (index.keys[slot] == key) return candidate;
    slot = (slot + 1) & index.mask;
  }
}

void VoxelMap::buildNeighborIndex() const {
  auto index = std::make_unique<NeighborIndex>();

  // 1) Every observed voxel with its integer cell index.
  struct Source {
    Eigen::Vector3i cell;
    const Voxel* voxel;
    Vector3d centroid;
  };
  std::vector<Source> sources;
  sources.reserve(num_observed_);
  for (const auto& entry : entries_) {
    if (!entry.second.voxel.observed) continue;
    sources.push_back(Source{entry.second.index, &entry.second.voxel,
                             entry.second.voxel.centroid()});
  }
  if (sources.empty()) {
    neighbors_ = std::move(index);
    return;
  }

  // Integer offsets of the seven probes (self first, then the six faces), in the
  // same order as neighbor_offsets_.
  std::vector<Eigen::Vector3i> index_offsets;
  index_offsets.reserve(neighbor_offsets_.size());
  for (const Vector3d& offset : neighbor_offsets_) {
    index_offsets.push_back(
        Eigen::Vector3i(static_cast<int>(std::llround(offset.x() * inv_voxel_size_)),
                        static_cast<int>(std::llround(offset.y() * inv_voxel_size_)),
                        static_cast<int>(std::llround(offset.z() * inv_voxel_size_))));
  }

  // 2) Enumerate the (candidate voxel, cell) pairs and sort them by cell, then by
  //    probe rank. A single sort replaces the per-cell hash map this used to
  //    need: the cells come out grouped, and inside a cell the candidates come
  //    out in probe order, which is the order the reference lookup scans them in.
  struct Candidate {
    uint64_t key;
    int32_t source;
    uint8_t rank;
  };
  std::vector<Candidate> candidates;
  candidates.reserve(index_offsets.size() * sources.size());
  for (size_t rank = 0; rank < index_offsets.size(); ++rank) {
    for (size_t i = 0; i < sources.size(); ++i) {
      candidates.push_back(Candidate{hashVoxel(sources[i].cell - index_offsets[rank]),
                                     static_cast<int32_t>(i), static_cast<uint8_t>(rank)});
    }
  }
  std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
    if (a.key != b.key) return a.key < b.key;
    return a.rank < b.rank;
  });

  // 3) One slice per distinct cell, in sorted order.
  std::vector<uint64_t> cell_keys;
  index->nodes.reserve(candidates.size());
  for (size_t i = 0; i < candidates.size();) {
    const uint64_t key = candidates[i].key;
    index->cell_begin.push_back(static_cast<int32_t>(index->nodes.size()));
    size_t j = i;
    while (j < candidates.size() && candidates[j].key == key) {
      const Source& source = sources[static_cast<size_t>(candidates[j].source)];
      NeighborNode node;
      node.voxel = source.voxel;
      node.centroid = source.centroid;
      node.rank = candidates[j].rank;
      index->nodes.push_back(node);
      ++j;
    }
    index->cell_count.push_back(static_cast<int32_t>(j - i));
    cell_keys.push_back(key);
    i = j;
  }

  // 4) Flat open-addressed cell table (same shape as QueryIndex).
  size_t capacity = 16;
  while (capacity < 2 * cell_keys.size()) capacity <<= 1;
  index->mask = capacity - 1;
  index->keys.assign(capacity, 0);
  index->cell_of_slot.assign(capacity, -1);
  for (size_t c = 0; c < cell_keys.size(); ++c) {
    uint64_t slot = mixHash(cell_keys[c]) & index->mask;
    while (index->cell_of_slot[slot] >= 0) slot = (slot + 1) & index->mask;
    index->keys[slot] = cell_keys[c];
    index->cell_of_slot[slot] = static_cast<int32_t>(c);
  }
  neighbors_ = std::move(index);
}

void VoxelMap::buildQueryIndexes() const {
  if (!query_) buildQueryIndex();
  if (!neighbors_) buildNeighborIndex();
}

const VoxelMap::NeighborIndex& VoxelMap::neighborIndex() const {
  if (!neighbors_) buildNeighborIndex();
  return *neighbors_;
}

const Voxel* VoxelMap::resolveFast(const Vector3d& point) const {
  const NeighborIndex& index = neighborIndex();
  if (index.nodes.empty()) return nullptr;
  const uint64_t key = hashOf(point);
  uint64_t slot = mixHash(key) & index.mask;
  int32_t cell = -1;
  while (true) {
    const int32_t candidate = index.cell_of_slot[slot];
    if (candidate < 0) return nullptr;
    if (index.keys[slot] == key) {
      cell = candidate;
      break;
    }
    slot = (slot + 1) & index.mask;
  }
  const size_t begin = static_cast<size_t>(index.cell_begin[static_cast<size_t>(cell)]);
  const size_t count = static_cast<size_t>(index.cell_count[static_cast<size_t>(cell)]);
  // voxelAtFast(point) first: the voxel that *contains* the point wins even if a
  // neighbour's centroid is closer (that is the reference behaviour, because the
  // solver asks for the containing voxel before the fallback).
  if (count > 0 && index.nodes[begin].rank == 0) return index.nodes[begin].voxel;
  double best_sq = std::numeric_limits<double>::max();
  const Voxel* best = nullptr;
  for (size_t k = begin; k < begin + count; ++k) {
    const NeighborNode& node = index.nodes[k];
    const double sq = (point - node.centroid).squaredNorm();
    if (sq < best_sq) {
      best_sq = sq;
      best = node.voxel;
    }
  }
  return best;
}

const Voxel* VoxelMap::nearestObservedVoxelFast(const Vector3d& point) const {
  double best_sq = std::numeric_limits<double>::max();
  const Voxel* best = nullptr;
  // Same candidate order and tie-breaking as nearestObservedVoxel(): self, then
  // +x, -x, +y, -y, +z, -z, keeping the first of equal distances.
  for (const Vector3d& offset : neighbor_offsets_) {
    const Voxel* candidate = voxelAtFast(point + offset);
    if (candidate == nullptr) continue;
    const double sq = (point - candidate->centroid()).squaredNorm();
    if (sq < best_sq) {
      best_sq = sq;
      best = candidate;
    }
  }
  return best;
}

const Voxel* VoxelMap::voxelAt(const Vector3d& point) const { return voxel(hashOf(point)); }

const Voxel* VoxelMap::nearestObservedVoxel(const Vector3d& point) const {
  double best_sq = std::numeric_limits<double>::max();
  const Voxel* best = nullptr;
  for (const Vector3d& offset : neighbor_offsets_) {
    const Voxel* candidate = voxelAt(point + offset);
    if (candidate == nullptr) continue;
    const double sq = (point - candidate->centroid()).squaredNorm();
    if (sq < best_sq) {
      best_sq = sq;
      best = candidate;
    }
  }
  return best;
}

}  // namespace bievr
