// SPDX-License-Identifier: BSD-3-Clause

#include "pcl_bievr/bievr_common.h"

#include <array>
#include <queue>
#include <unordered_set>

namespace bievr {

// ---------------------------------------------------------------------------
// ChunkPool
// ---------------------------------------------------------------------------

ChunkPool::ChunkPool(int workers) {
  threads_.reserve(static_cast<size_t>(std::max(1, workers)));
  for (int i = 0; i < std::max(1, workers); ++i) {
    threads_.emplace_back([this]() { workerLoop(); });
  }
}

ChunkPool::~ChunkPool() {
  {
    std::lock_guard<std::mutex> lock(mutex_);
    stop_ = true;
    ++generation_;
  }
  start_cv_.notify_all();
  for (std::thread& worker : threads_) {
    if (worker.joinable()) worker.join();
  }
}

void ChunkPool::workerLoop() {
  uint64_t seen = 0;
  while (true) {
    {
      std::unique_lock<std::mutex> lock(mutex_);
      start_cv_.wait(lock, [this, seen]() { return stop_ || generation_ != seen; });
      if (stop_) return;
      seen = generation_;
    }
    drain();
    {
      std::lock_guard<std::mutex> lock(mutex_);
      ++finished_;
    }
    done_cv_.notify_all();
  }
}

void ChunkPool::drain() {
  while (true) {
    int chunk = 0;
    const std::function<void(int)>* job = nullptr;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (next_ >= chunks_ || job_ == nullptr) return;
      chunk = next_++;
      job = job_;
    }
    (*job)(chunk);
  }
}

void ChunkPool::run(int chunks, const std::function<void(int)>& job) {
  if (chunks <= 0) return;
  if (threads_.empty()) {
    for (int c = 0; c < chunks; ++c) job(c);
    return;
  }
  {
    std::lock_guard<std::mutex> lock(mutex_);
    job_ = &job;
    chunks_ = chunks;
    next_ = 0;
    finished_ = 0;
    ++generation_;
  }
  start_cv_.notify_all();
  drain();
  std::unique_lock<std::mutex> lock(mutex_);
  done_cv_.wait(lock, [this]() { return finished_ == static_cast<int>(threads_.size()); });
  job_ = nullptr;
  chunks_ = 0;
  next_ = 0;
}

// ---------------------------------------------------------------------------
// NearestNeighborGrid
// ---------------------------------------------------------------------------

void NearestNeighborIndex::clear() {
  nodes_.clear();
  indices_.clear();
  px_.clear();
  py_.clear();
  pz_.clear();
  points_ = nullptr;
}

void NearestNeighborIndex::build(const Matrix3X& points, int leaf_size) {
  points_ = &points;
  leaf_size_ = std::max(1, leaf_size);
  nodes_.clear();
  indices_.clear();
  const Eigen::Index n = points.cols();
  if (n == 0) return;
  indices_.resize(static_cast<size_t>(n));
  for (Eigen::Index i = 0; i < n; ++i) indices_[static_cast<size_t>(i)] = static_cast<uint32_t>(i);
  nodes_.reserve(static_cast<size_t>(2 * n / leaf_size_ + 8));
  buildRecursive(0, static_cast<int>(n));  // creates node 0 == root
  nodes_.shrink_to_fit();
  // Materialise the tree order (one pass, once per build) so that a leaf scan is
  // three sequential streams instead of 16 gathers.
  px_.resize(static_cast<size_t>(n));
  py_.resize(static_cast<size_t>(n));
  pz_.resize(static_cast<size_t>(n));
  for (Eigen::Index k = 0; k < n; ++k) {
    const Vector3d p = points.col(indices_[static_cast<size_t>(k)]);
    px_[static_cast<size_t>(k)] = p(0);
    py_[static_cast<size_t>(k)] = p(1);
    pz_[static_cast<size_t>(k)] = p(2);
  }
}

// Recursive median split; returns the node id. Node 0 is the root.
int NearestNeighborIndex::buildRecursive(int begin, int end) {
  const int node_id = static_cast<int>(nodes_.size());
  nodes_.emplace_back();

  int axis = 0;
  int mid = (begin + end) / 2;
  bool leaf = false;
  {
    // Careful: nodes_ may reallocate during the recursion below, so no reference
    // to a node is kept across a recursive call.
    Node& node = nodes_[static_cast<size_t>(node_id)];
    node.begin = begin;
    node.end = end;
    node.min = points_->col(indices_[static_cast<size_t>(begin)]);
    node.max = node.min;
    for (int i = begin; i < end; ++i) {
      const Vector3d& p = points_->col(indices_[static_cast<size_t>(i)]);
      node.min = node.min.cwiseMin(p);
      node.max = node.max.cwiseMax(p);
    }
    if (end - begin <= leaf_size_) {
      leaf = true;
    } else {
      const Vector3d extent = node.max - node.min;
      if (extent(1) > extent(axis)) axis = 1;
      if (extent(2) > extent(axis)) axis = 2;
      // (mid is only used to partition; the split value itself is not stored.)
      std::nth_element(indices_.begin() + begin, indices_.begin() + mid, indices_.begin() + end,
                       [this, axis](uint32_t a, uint32_t b) {
                         return (*points_)(axis, a) < (*points_)(axis, b);
                       });
    }
  }
  if (leaf) return node_id;

  const int left = buildRecursive(begin, mid);
  const int right = buildRecursive(mid, end);
  nodes_[static_cast<size_t>(node_id)].left = left;
  nodes_[static_cast<size_t>(node_id)].right = right;
  return node_id;
}

void NearestNeighborIndex::search(int node_id, const Vector3d& query, double& best_sq,
                                  int64_t& best_idx) const {
  // Iterative traversal with an explicit stack: first visit the nearer child,
  // then the other one only if its bounding box can still contain a closer point.
  int stack[128];
  int stack_size = 0;
  stack[stack_size++] = node_id;

  while (stack_size > 0) {
    const int id = stack[--stack_size];
    const Node& node = nodes_[static_cast<size_t>(id)];

    // Distance to the node's bounding box.
    const Vector3d clamped = query.cwiseMax(node.min).cwiseMin(node.max);
    if ((query - clamped).squaredNorm() >= best_sq) continue;

    if (node.left < 0) {
      for (int i = node.begin; i < node.end; ++i) {
        // Same expression on the same values as before, only read sequentially
        // (see px_ in the header) - the traversal order is unchanged, so the
        // chosen index is too.
        const Vector3d d(px_[static_cast<size_t>(i)] - query(0),
                         py_[static_cast<size_t>(i)] - query(1),
                         pz_[static_cast<size_t>(i)] - query(2));
        const double sq = d.squaredNorm();
        if (sq < best_sq) {
          best_sq = sq;
          best_idx = static_cast<int64_t>(indices_[static_cast<size_t>(i)]);
        }
      }
      continue;
    }

    const Node& left = nodes_[static_cast<size_t>(node.left)];
    const Node& right = nodes_[static_cast<size_t>(node.right)];
    const Vector3d left_clamped = query.cwiseMax(left.min).cwiseMin(left.max);
    const Vector3d right_clamped = query.cwiseMax(right.min).cwiseMin(right.max);
    const double left_d = (query - left_clamped).squaredNorm();
    const double right_d = (query - right_clamped).squaredNorm();
    // Push the farther child first so that the nearer one is processed first.
    if (left_d < right_d) {
      if (right_d < best_sq && stack_size < 127) stack[stack_size++] = node.right;
      if (left_d < best_sq && stack_size < 127) stack[stack_size++] = node.left;
    } else {
      if (left_d < best_sq && stack_size < 127) stack[stack_size++] = node.left;
      if (right_d < best_sq && stack_size < 127) stack[stack_size++] = node.right;
    }
  }
}

bool NearestNeighborIndex::nearest(const Vector3d& query, double& sq_distance,
                                   double max_distance) const {
  Eigen::Index index = -1;
  return nearest(query, sq_distance, index, max_distance);
}

bool NearestNeighborIndex::nearest(const Vector3d& query, double& sq_distance, Eigen::Index& index,
                                   double max_distance) const {
  index = -1;
  if (empty()) return false;
  double best_sq = max_distance * max_distance;  // may be +inf
  int64_t best_idx = -1;
  search(0, query, best_sq, best_idx);
  if (best_idx < 0) return false;
  sq_distance = best_sq;
  index = static_cast<Eigen::Index>(best_idx);
  return true;
}

void NearestNeighborIndex::searchK(int node_id, const Vector3d& query, int k, int& count,
                                  double& worst_sq, int64_t* indices, double* sq) const {
  const Node& node = nodes_[static_cast<size_t>(node_id)];
  const Vector3d clamped = query.cwiseMax(node.min).cwiseMin(node.max);
  if ((query - clamped).squaredNorm() >= worst_sq) return;

  if (node.left < 0) {
    for (int i = node.begin; i < node.end; ++i) {
      const uint32_t pi = indices_[static_cast<size_t>(i)];
      const Vector3d dv(px_[static_cast<size_t>(i)] - query(0),
                        py_[static_cast<size_t>(i)] - query(1),
                        pz_[static_cast<size_t>(i)] - query(2));
      const double d = dv.squaredNorm();
      if (d >= worst_sq && count >= k) continue;
      // Insertion into the sorted (ascending) top-k list.
      int pos = (count < k) ? count : k - 1;
      while (pos > 0 && sq[pos - 1] > d) {
        if (pos < k) {
          sq[pos] = sq[pos - 1];
          indices[pos] = indices[pos - 1];
        }
        --pos;
      }
      if (pos < k && (count < k || d < sq[k - 1])) {
        sq[pos] = d;
        indices[pos] = static_cast<int64_t>(pi);
        if (count < k) ++count;
      }
      worst_sq = (count >= k) ? sq[k - 1] : worst_sq;
    }
    return;
  }
  const Node& left = nodes_[static_cast<size_t>(node.left)];
  const Node& right = nodes_[static_cast<size_t>(node.right)];
  const double left_d = (query - query.cwiseMax(left.min).cwiseMin(left.max)).squaredNorm();
  const double right_d = (query - query.cwiseMax(right.min).cwiseMin(right.max)).squaredNorm();
  if (left_d < right_d) {
    searchK(node.left, query, k, count, worst_sq, indices, sq);
    searchK(node.right, query, k, count, worst_sq, indices, sq);
  } else {
    searchK(node.right, query, k, count, worst_sq, indices, sq);
    searchK(node.left, query, k, count, worst_sq, indices, sq);
  }
}

size_t NearestNeighborIndex::nearestK(const Vector3d& query, int k, double max_distance,
                                      int64_t* out_indices, double* out_sq_distances) const {
  if (empty() || k <= 0) return 0;
  std::vector<int64_t> local_idx(static_cast<size_t>(k), -1);
  std::vector<double> local_sq(static_cast<size_t>(k), std::numeric_limits<double>::infinity());
  int count = 0;
  double worst_sq = max_distance * max_distance;
  searchK(0, query, k, count, worst_sq, local_idx.data(), local_sq.data());
  for (int i = 0; i < count; ++i) {
    out_indices[i] = local_idx[static_cast<size_t>(i)];
    if (out_sq_distances != nullptr) out_sq_distances[i] = local_sq[static_cast<size_t>(i)];
  }
  return static_cast<size_t>(count);
}

size_t NearestNeighborIndex::countWithin(const Matrix3X& queries, double max_distance) const {
  size_t count = 0;
  for (Eigen::Index i = 0; i < queries.cols(); ++i) {
    double sq = 0.0;
    if (nearest(queries.col(i), sq, max_distance)) ++count;
  }
  return count;
}

// ---------------------------------------------------------------------------
// Kernel / intensity helpers
// ---------------------------------------------------------------------------

Eigen::MatrixXf buildGaussianKernel(int radius, double sigma) {
  const int size = 2 * radius + 1;
  Eigen::MatrixXf kernel(size, size);
  double sum = 0.0;
  for (int y = -radius; y <= radius; ++y) {
    for (int x = -radius; x <= radius; ++x) {
      const double v = std::exp(-(x * x + y * y) / (2.0 * sigma * sigma));
      kernel(y + radius, x + radius) = static_cast<float>(v);
      sum += v;
    }
  }
  if (sum > 0.0) kernel /= static_cast<float>(sum);
  return kernel;
}

void normalizeIntensityRobust(std::vector<double>& values, double lo_percentile,
                              double hi_percentile, double out_min, double out_max) {
  std::vector<double> valid;
  valid.reserve(values.size());
  for (const double v : values) {
    if (std::isfinite(v) && v >= 0.0) valid.push_back(v);
  }
  if (valid.size() < 2) {
    for (double& v : values) {
      if (std::isfinite(v) && v >= 0.0) v = out_min;
      else v = -1.0;
    }
    return;
  }
  const auto lo_it = valid.begin() + static_cast<Eigen::Index>(
                                          (lo_percentile / 100.0) * (valid.size() - 1));
  const auto hi_it = valid.begin() + static_cast<Eigen::Index>(
                                          (hi_percentile / 100.0) * (valid.size() - 1));
  std::nth_element(valid.begin(), lo_it, valid.end());
  const double lo = *lo_it;
  std::nth_element(valid.begin(), hi_it, valid.end());
  const double hi = *hi_it;
  const double scale = (hi - lo > 1e-12) ? (out_max - out_min) / (hi - lo) : 0.0;
  for (double& v : values) {
    if (!std::isfinite(v) || v < 0.0) {
      v = -1.0;
      continue;
    }
    double out = out_min + (v - lo) * scale;
    out = std::min(out_max, std::max(out_min, out));
    v = out;
  }
}

std::vector<Eigen::Index> strideSubsample(Eigen::Index n, int64_t max_points) {
  std::vector<Eigen::Index> indices;
  if (n <= 0) return indices;
  if (max_points <= 0 || n <= max_points) {
    indices.resize(static_cast<size_t>(n));
    for (Eigen::Index i = 0; i < n; ++i) indices[static_cast<size_t>(i)] = i;
    return indices;
  }
  const int64_t stride = (n + max_points - 1) / max_points;
  for (Eigen::Index i = 0; i < n; i += stride) indices.push_back(i);
  return indices;
}

}  // namespace bievr
