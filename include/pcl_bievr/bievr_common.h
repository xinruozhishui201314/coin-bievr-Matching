// SPDX-License-Identifier: BSD-3-Clause
//
// Common types, SE(3) helpers, robust kernels and a dependency-free exact
// nearest-neighbour grid used by the BIEVR registration core.
//
// The mathematical conventions used throughout this library are:
//   * A pose T_AB maps points from frame B into frame A:  p_A = T_AB * p_B.
//   * A pose is updated on the right (body/source frame perturbation):
//         T <- T * Exp(xi),   xi = [omega(0..2), v(3..5)]
//     with Exp(xi).linear() = SO3Exp(omega) and Exp(xi).translation() = v.
//     This is the same parameterisation used by COIN-BIEVR's LSQ optimiser, so
//     the published Jacobians carry over unchanged.
//
// Everything here is PCL independent; the PCL adapter (pcl_bievr/bievr_registration.h)
// sits on top of this core.

#ifndef PCL_BIEVR_BIEVR_COMMON_H_
#define PCL_BIEVR_BIEVR_COMMON_H_

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace bievr {

using Vector3d = Eigen::Vector3d;
using Vector2d = Eigen::Vector2d;
using Vector6d = Eigen::Matrix<double, 6, 1>;
using Matrix2d = Eigen::Matrix2d;
using Matrix3d = Eigen::Matrix3d;
using Matrix6d = Eigen::Matrix<double, 6, 6>;
using Row6d = Eigen::Matrix<double, 1, 6, Eigen::RowMajor>;
using Matrix3X = Eigen::Matrix<double, 3, Eigen::Dynamic>;
using Isometry3d = Eigen::Isometry3d;

/// Point container: one column per point.
using PointMatrix = Matrix3X;

// ---------------------------------------------------------------------------
// SO(3) / SE(3) helpers
// ---------------------------------------------------------------------------

/// 3x3 skew-symmetric matrix such that skew(a) * b == a.cross(b).
inline Matrix3d skew(const Vector3d& a) {
  Matrix3d s;
  s << 0.0, -a.z(), a.y(), a.z(), 0.0, -a.x(), -a.y(), a.x(), 0.0;
  return s;
}

/// Exponential map on SO(3). Uses the Taylor expansion near zero so that it is
/// well conditioned (and continuous in its derivative) for tiny rotations.
inline Matrix3d so3Exp(const Vector3d& omega) {
  const double theta_sq = omega.squaredNorm();
  if (theta_sq < 1e-20) {
    // Exp(w) ~= I + [w]x + 0.5 [w]x^2
    const Matrix3d W = skew(omega);
    return Matrix3d::Identity() + W + 0.5 * W * W;
  }
  const double theta = std::sqrt(theta_sq);
  const double a = std::sin(theta) / theta;
  const double b = (1.0 - std::cos(theta)) / theta_sq;
  const Matrix3d W = skew(omega);
  return Matrix3d::Identity() + a * W + b * W * W;
}

inline Vector3d so3Log(const Matrix3d& R) {
  const double cos_theta = std::min(1.0, std::max(-1.0, 0.5 * (R.trace() - 1.0)));
  const double theta = std::acos(cos_theta);
  const Vector3d w(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));
  if (theta < 1e-8) {
    return Vector3d(0.5 * w);  // sin(theta)/theta -> 1
  }
  if (M_PI - theta < 1e-4) {
    // Near pi the skew part vanishes; recover the axis from the symmetric part.
    Eigen::SelfAdjointEigenSolver<Matrix3d> es(0.5 * (R + Matrix3d::Identity()));
    const Vector3d axis = es.eigenvectors().col(2).normalized();
    const double sign = (w.dot(axis) < 0.0) ? -1.0 : 1.0;
    return Vector3d(sign * theta * axis);
  }
  return Vector3d((theta / (2.0 * std::sin(theta))) * w);
}

/// Rodrigues Jacobian V(omega) with Exp([omega,v]) = [R, V v].
inline Matrix3d so3LeftJacobian(const Vector3d& omega) {
  const double theta_sq = omega.squaredNorm();
  const Matrix3d W = skew(omega);
  if (theta_sq < 1e-20) {
    return Matrix3d::Identity() + 0.5 * W + (1.0 / 6.0) * W * W;
  }
  const double theta = std::sqrt(theta_sq);
  const double a = (1.0 - std::cos(theta)) / theta_sq;
  const double b = (theta - std::sin(theta)) / (theta_sq * theta);
  return Matrix3d::Identity() + a * W + b * W * W;
}

inline Matrix3d so3LeftJacobianInverse(const Vector3d& omega) {
  const double theta_sq = omega.squaredNorm();
  const Matrix3d W = skew(omega);
  if (theta_sq < 1e-20) {
    return Matrix3d::Identity() - 0.5 * W + (1.0 / 12.0) * W * W;
  }
  const double theta = std::sqrt(theta_sq);
  const double half = 0.5 * theta;
  const double cot_half = 1.0 / std::tan(half);
  const double c = (1.0 / theta_sq) * (1.0 - half * cot_half);
  return Matrix3d::Identity() - 0.5 * W + c * W * W;
}

/// Pose increment used by the optimiser: T <- T * Exp(xi) with
/// Exp(xi) = [SO3Exp(omega), v]. The translation part is expressed in the
/// body frame of T, exactly as in COIN-BIEVR's `xi = x0 * delta`.
inline Isometry3d expUpdate(const Vector6d& xi) {
  Isometry3d d = Isometry3d::Identity();
  d.linear() = so3Exp(xi.head<3>());
  d.translation() = xi.tail<3>();
  return d;
}

/// Inverse of expUpdate(): se3Log(expUpdate(xi)) == xi exactly (the translation
/// part is *linear* in xi, not the SE(3) V(omega) v form). Keeping the two
/// consistent matters because the solver's Jacobian is derived for exactly this
/// parametrisation (p <- R p + t).
inline Vector6d se3Log(const Isometry3d& T) {
  Vector6d xi;
  xi.head<3>() = so3Log(T.linear());
  xi.tail<3>() = T.translation();
  return xi;
}

/// SE(3) logarithm in the group-exponential sense, [phi, V(phi)^-1 t]. Only
/// needed when composing group exponentials; the solver uses se3Log().
inline Vector6d se3LogGroup(const Isometry3d& T) {
  Vector6d xi;
  const Vector3d omega = so3Log(T.linear());
  xi.head<3>() = omega;
  xi.tail<3>() = so3LeftJacobianInverse(omega) * T.translation();
  return xi;
}

// ---------------------------------------------------------------------------
// Robust loss
// ---------------------------------------------------------------------------

/// Huber loss rho(r) and its IRLS weight w(r) = rho'(r) / r.
inline double huberLoss(double r, double delta) {
  const double a = std::abs(r);
  if (a <= delta) return 0.5 * r * r;
  return delta * (a - 0.5 * delta);
}

inline double huberWeight(double r, double delta) {
  const double a = std::abs(r);
  if (a <= delta) return 1.0;
  return (a > 0.0) ? delta / a : 1.0;
}

// ---------------------------------------------------------------------------
// Voxel hashing (identical to COIN-BIEVR: 21 bits per axis, 63-bit Morton code)
// ---------------------------------------------------------------------------

inline uint64_t expandBits(int32_t v) {
  uint64_t x = static_cast<uint64_t>(v + (1 << 20)) & 0x1fffffULL;
  x = (x | (x << 32)) & 0x1f00000000ffffULL;
  x = (x | (x << 16)) & 0x1f0000ff0000ffULL;
  x = (x | (x << 8)) & 0x100f00f00f00f00fULL;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3ULL;
  x = (x | (x << 2)) & 0x1249249249249249ULL;
  return x;
}

/// Multiplicative mix for open-addressed tables keyed by a voxel hash: the Morton
/// code of `hashVoxel` has very structured low bits, which makes linear probing
/// degenerate. `mixHash` spreads them (Knuth's 64-bit constant, high bits out).
inline uint64_t mixHash(uint64_t h) {
  h ^= h >> 33;
  h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33;
  h *= 0xc4ceb9fe1a85ec53ULL;
  h ^= h >> 33;
  return h;
}

inline uint64_t hashVoxel(const Eigen::Vector3i& v) {
  return expandBits(v.x()) | (expandBits(v.y()) << 1) | (expandBits(v.z()) << 2);
}

/// Integer voxel index of `p` for the given (positive) voxel size.
inline Eigen::Vector3i voxelIndex(const Vector3d& p, double inv_voxel_size) {
  return Eigen::Vector3i(static_cast<int>(std::floor(p.x() * inv_voxel_size)),
                         static_cast<int>(std::floor(p.y() * inv_voxel_size)),
                         static_cast<int>(std::floor(p.z() * inv_voxel_size)));
}

// ---------------------------------------------------------------------------
// Exact nearest-neighbour grid
// ---------------------------------------------------------------------------

/// Static exact nearest-neighbour index (KD-tree over a 3xN point matrix).
///
/// Used for the PCL compatible getFitnessScore(), for inlier/overlap statistics
/// and by the test baselines. Median-split construction, iterative query with
/// bounding-box pruning: exact within the queried radius and fast enough to be
/// called once per registration.
class NearestNeighborIndex {
 public:
  NearestNeighborIndex() = default;

  /// Builds the index over `points` (kept by reference, do not modify while the
  /// index is in use). `leaf_size` is the number of points per leaf.
  void build(const Matrix3X& points, int leaf_size = 16);
  void clear();

  bool empty() const { return points_ == nullptr || points_->cols() == 0; }
  size_t size() const { return points_ ? static_cast<size_t>(points_->cols()) : 0u; }

  /// Squared distance to the nearest stored point. Returns false if no point is
  /// within `max_distance` (default: unbounded).
  bool nearest(const Vector3d& query, double& sq_distance,
               double max_distance = std::numeric_limits<double>::infinity()) const;
  bool nearest(const Vector3d& query, double& sq_distance, Eigen::Index& index,
               double max_distance = std::numeric_limits<double>::infinity()) const;

  /// The `k` nearest stored points within `max_distance`, sorted by distance
  /// (nearest first). Returns how many were found (<= k). Used by the per-point
  /// plane model, which needs a neighbourhood rather than a single point.
  size_t nearestK(const Vector3d& query, int k, double max_distance, int64_t* out_indices,
                  double* out_sq_distances = nullptr) const;

  /// Number of query points that have a neighbour closer than `max_distance`
  /// (i.e. the number of non-empty neighbourhoods, not the number of pairs).
  size_t countWithin(const Matrix3X& queries, double max_distance) const;

 private:
  // 64 bytes exactly: a node visit is then a single cache line, and the whole
  // tree of a 30k-point cloud stays close to L2. The split axis and value are
  // not stored - the traversal never reads them (the bounding boxes do the
  // pruning), and dropping them is what makes the node fit one line.
  struct Node {
    int begin = 0;   ///< first index in indices_
    int end = 0;     ///< one past the last index
    int left = -1;   ///< child node ids, -1 for leaves
    int right = -1;
    Eigen::Vector3d min = Eigen::Vector3d::Zero();
    Eigen::Vector3d max = Eigen::Vector3d::Zero();
  };

  int buildRecursive(int begin, int end);
  void search(int node, const Vector3d& query, double& best_sq, int64_t& best_idx) const;
  void searchK(int node, const Vector3d& query, int k, int& count, double& worst_sq,
               int64_t* indices, double* sq) const;

  std::vector<Node> nodes_;
  std::vector<uint32_t> indices_;
  /// The points again, in tree order: `sorted_[k] == points_->col(indices_[k])`.
  /// A leaf scan used to gather 16 columns out of the caller's matrix, i.e. 16
  /// independent cache lines per leaf, while the k-NN query is 28 % of a
  /// linearisation and issues ~14 serial misses. Contiguous storage turns that
  /// into three sequential streams and lets the loop vectorise. Kept
  /// structure-of-arrays rather than Matrix3X so a leaf's 16 points are 3 x 128 B
  /// instead of 16 x 24 B scattered. Storing them in *indices_ order* (not sorted
  /// by value) is what keeps the result bit-identical: a leaf is scanned in
  /// exactly the sequence it was scanned in before, so even tie-breaking between
  /// two equidistant points is unchanged.
  std::vector<double> px_;
  std::vector<double> py_;
  std::vector<double> pz_;
  const Matrix3X* points_ = nullptr;
  int leaf_size_ = 16;
};

// ---------------------------------------------------------------------------
// Small utilities
// ---------------------------------------------------------------------------

/// Gaussian kernel with integer radius `radius` (side 2*radius+1), normalised.
Eigen::MatrixXf buildGaussianKernel(int radius, double sigma);

/// COIN-BIEVR's heuristic sigma for a given kernel radius.
inline double sigmaFromRadius(int radius) {
  const int ksize = 2 * radius + 1;
  return 0.3 * ((ksize - 1) * 0.5 - 1.0) + 0.8;
}

/// Robust [lo, hi] percentile scaling of a per-point channel, used to bring raw
/// intensities into a comparable range. Negative entries are treated as
/// "unknown" and left untouched (they are skipped when the statistics are
/// computed); the caller is responsible for interpreting negative values as
/// invalid. Values are mapped to [0, 255] which is the range COIN-BIEVR's
/// intensity weight is tuned for.
void normalizeIntensityRobust(std::vector<double>& values, double lo_percentile = 5.0,
                              double hi_percentile = 95.0, double out_min = 0.0,
                              double out_max = 255.0);

/// Deterministic thinning: returns the indices of at most `max_points` entries,
/// chosen by striding over the input order.
std::vector<Eigen::Index> strideSubsample(Eigen::Index n, int64_t max_points);

/// A fixed set of worker threads that runs a chunk-indexed job on demand.
///
/// The solver linearises the whole cloud once per Gauss-Newton trial, i.e. tens
/// to hundreds of times per frame, and each of those passes used to create and
/// join its threads. At the realtime preset that is 3.1 % of the linearisation
/// time (measured with rdtsc counters) spent creating threads for work that lasts
/// a millisecond - the pool pays it once.
///
/// Determinism is untouched: the job is handed out by chunk index, and the caller
/// reduces the per-chunk results in index order, so which thread runs which chunk
/// cannot influence a single bit of the result (this is the same contract the
/// per-pass threads had). The calling thread participates, so `threads` workers
/// means `threads` + 1 threads are active during a run - the pool is sized n-1.
class ChunkPool {
 public:
  explicit ChunkPool(int workers);
  ~ChunkPool();
  ChunkPool(const ChunkPool&) = delete;
  ChunkPool& operator=(const ChunkPool&) = delete;

  /// Runs `job(chunk)` for every chunk in [0, chunks) and returns when all of
  /// them are finished. `job` must not throw. Not re-entrant, not thread-safe:
  /// one pool is driven by one thread at a time.
  void run(int chunks, const std::function<void(int)>& job);

  /// Number of worker threads (the calling thread is not counted).
  int workers() const { return static_cast<int>(threads_.size()); }

 private:
  void workerLoop();
  void drain();

  std::vector<std::thread> threads_;
  std::mutex mutex_;
  std::condition_variable start_cv_;
  std::condition_variable done_cv_;
  const std::function<void(int)>* job_ = nullptr;
  int chunks_ = 0;
  int next_ = 0;
  int finished_ = 0;
  uint64_t generation_ = 0;
  bool stop_ = false;
};

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_COMMON_H_
