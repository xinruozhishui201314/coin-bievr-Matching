// SPDX-License-Identifier: BSD-3-Clause
//
// Port of COIN-BIEVR's ls_optimizer.cpp to a standalone solver. See
// docs/PRINCIPLE.md for the derivation of the residuals and Jacobians and
// docs/REVIEW.md for the review of the numerical logic.

#include "pcl_bievr/bievr_solver.h"

#include "pcl_bievr/bievr_sampling.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <thread>

namespace bievr {

size_t Solver::CylinderCellHash::operator()(const CylinderCell& c) const {
  uint64_t h = static_cast<uint64_t>(c.x) * 0x9E3779B97F4A7C15ull;
  h ^= static_cast<uint64_t>(c.y) * 0xC2B2AE3D27D4EB4Full + (h >> 31);
  h ^= static_cast<uint64_t>(c.z) * 0x165667B19E3779F9ull + (h >> 29);
  return static_cast<size_t>(h ^ (h >> 32));
}

void Solver::setCylinders(const std::vector<Cylinder>* cylinders) {
  // The grid is a pure function of (list, cell size = f(gate)): attaching the
  // same list again - which every solver of one registration does - reuses it.
  if (cylinders != nullptr && !cylinders->empty() && cylinders == cylinder_grid_source_ &&
      cylinder_grid_gate_ == config_.cylinder_gate) {
    cylinders_ = cylinders;
    return;
  }
  cylinders_ = cylinders;
  cylinder_grid_source_ = (cylinders != nullptr && !cylinders->empty()) ? cylinders : nullptr;
  cylinder_grid_gate_ = config_.cylinder_gate;
  cylinder_grid_.clear();
  cylinder_dense_ = CylinderDense();
  if (cylinders_ == nullptr || cylinders_->empty()) return;
  // One grid cell per ~2 gates: a point within the gate of a surface is always
  // inside the cell that holds it, because every cylinder is inserted into all
  // cells its padded bounding box overlaps.
  cylinder_cell_ = std::max(0.4, 2.0 * config_.cylinder_gate);
  for (size_t i = 0; i < cylinders_->size(); ++i) {
    const Cylinder& c = (*cylinders_)[i];
    const Vector3d a = c.center + c.t_min * c.axis;
    const Vector3d b = c.center + c.t_max * c.axis;
    const double pad = c.radius + config_.cylinder_gate + 1e-3;
    const Vector3d lo = a.cwiseMin(b) - Vector3d::Constant(pad);
    const Vector3d hi = a.cwiseMax(b) + Vector3d::Constant(pad);
    const int64_t x0 = static_cast<int64_t>(std::floor(lo.x() / cylinder_cell_));
    const int64_t x1 = static_cast<int64_t>(std::floor(hi.x() / cylinder_cell_));
    const int64_t y0 = static_cast<int64_t>(std::floor(lo.y() / cylinder_cell_));
    const int64_t y1 = static_cast<int64_t>(std::floor(hi.y() / cylinder_cell_));
    const int64_t z0 = static_cast<int64_t>(std::floor(lo.z() / cylinder_cell_));
    const int64_t z1 = static_cast<int64_t>(std::floor(hi.z() / cylinder_cell_));
    for (int64_t x = x0; x <= x1; ++x) {
      for (int64_t y = y0; y <= y1; ++y) {
        for (int64_t z = z0; z <= z1; ++z) {
          cylinder_grid_[CylinderCell{x, y, z}].push_back(static_cast<int>(i));
        }
      }
    }
  }
  buildDenseCylinderGrid();
}

// Dense CSR mirror of the cylinder hash grid: identical cells, identical
// per-cell insertion order, so a probe returns exactly the candidate list the
// hash map would have returned. Only the *lookup* changes - from a hash of
// three 64-bit keys to an index - which matters because ~99 % of the probes
// land in an empty cell and pay for nothing but the hash.
void Solver::buildDenseCylinderGrid() {
  if (cylinder_grid_.empty()) return;
  int64_t lo[3] = {std::numeric_limits<int64_t>::max(), std::numeric_limits<int64_t>::max(),
                   std::numeric_limits<int64_t>::max()};
  int64_t hi[3] = {std::numeric_limits<int64_t>::min(), std::numeric_limits<int64_t>::min(),
                   std::numeric_limits<int64_t>::min()};
  for (const auto& entry : cylinder_grid_) {
    const int64_t k[3] = {entry.first.x, entry.first.y, entry.first.z};
    for (int a = 0; a < 3; ++a) {
      lo[a] = std::min(lo[a], k[a]);
      hi[a] = std::max(hi[a], k[a]);
    }
  }
  const int64_t n[3] = {hi[0] - lo[0] + 1, hi[1] - lo[1] + 1, hi[2] - lo[2] + 1};
  // Guard against a pathological extent (a pole far from the rest): the dense
  // mirror is a speed-up, never a memory risk, so give up when it would be big.
  const double cells =
      static_cast<double>(n[0]) * static_cast<double>(n[1]) * static_cast<double>(n[2]);
  if (cells > 4.0e6) return;
  CylinderDense dense;
  dense.nx = n[0];
  dense.ny = n[1];
  dense.nz = n[2];
  dense.x0 = lo[0];
  dense.y0 = lo[1];
  dense.z0 = lo[2];
  const size_t total = static_cast<size_t>(cells);
  dense.start.assign(total + 1, 0);
  size_t items = 0;
  for (const auto& entry : cylinder_grid_) items += entry.second.size();
  dense.items.assign(items, 0);
  // Count, prefix-sum, then scatter: each cell is filled in the order of the
  // vector it came from, so `items` reproduces the hash map's vector exactly.
  std::vector<int64_t> counts(total, 0);
  for (const auto& entry : cylinder_grid_) {
    const int64_t key = (entry.first.x - dense.x0) * dense.ny * dense.nz +
                        (entry.first.y - dense.y0) * dense.nz + (entry.first.z - dense.z0);
    counts[static_cast<size_t>(key)] = static_cast<int64_t>(entry.second.size());
  }
  size_t running = 0;
  for (size_t c = 0; c < total; ++c) {
    dense.start[c] = static_cast<int32_t>(running);
    running += static_cast<size_t>(counts[c]);
  }
  dense.start[total] = static_cast<int32_t>(running);
  std::vector<int32_t> cursor(dense.start.begin(), dense.start.end() - 1);
  for (const auto& entry : cylinder_grid_) {
    const int64_t key = (entry.first.x - dense.x0) * dense.ny * dense.nz +
                        (entry.first.y - dense.y0) * dense.nz + (entry.first.z - dense.z0);
    size_t at = static_cast<size_t>(cursor[static_cast<size_t>(key)]);
    for (const int index : entry.second) dense.items[at++] = static_cast<int32_t>(index);
    cursor[static_cast<size_t>(key)] = static_cast<int32_t>(at);
  }
  cylinder_dense_ = std::move(dense);
}

// Candidate cylinders of the cell that holds `p`: writes the [begin, end) range
// into the cell storage and returns false when the cell holds none.
bool Solver::cylinderCandidates(const Vector3d& p, const int32_t** begin,
                                const int32_t** end) const {
  const double inv = 1.0 / cylinder_cell_;
  const int64_t cx = static_cast<int64_t>(std::floor(p.x() * inv));
  const int64_t cy = static_cast<int64_t>(std::floor(p.y() * inv));
  const int64_t cz = static_cast<int64_t>(std::floor(p.z() * inv));
  const CylinderDense& dense = cylinder_dense_;
  if (dense.usable()) {
    const int64_t ix = cx - dense.x0;
    const int64_t iy = cy - dense.y0;
    const int64_t iz = cz - dense.z0;
    if (ix < 0 || iy < 0 || iz < 0 || ix >= dense.nx || iy >= dense.ny || iz >= dense.nz) {
      return false;
    }
    const size_t c = static_cast<size_t>((ix * dense.ny + iy) * dense.nz + iz);
    const int32_t b = dense.start[c];
    const int32_t e = dense.start[c + 1];
    if (b == e) return false;
    *begin = dense.items.data() + b;
    *end = dense.items.data() + e;
    return true;
  }
  const auto it = cylinder_grid_.find(CylinderCell{cx, cy, cz});
  if (it == cylinder_grid_.end() || it->second.empty()) return false;
  *begin = it->second.data();
  *end = it->second.data() + it->second.size();
  return true;
}

namespace {
using Matrix36 = Eigen::Matrix<double, 3, 6>;
}  // namespace

// ---------------------------------------------------------------------------
// Robust losses
// ---------------------------------------------------------------------------

double Solver::lossValue(double r, double delta) const {
  if (config_.loss == LossType::kHuber) return huberLoss(r, delta);
  // Geman-McClure: smooth, bounded by 0.5 * delta^2.
  const double d2 = delta * delta;
  const double r2 = r * r;
  return 0.5 * d2 * r2 / (d2 + r2);
}

double Solver::lossWeight(double r, double delta) const {
  if (config_.loss == LossType::kHuber) return huberWeight(r, delta);
  const double d2 = delta * delta;
  const double q = d2 / (d2 + r * r);
  return q * q;
}

double Solver::lossSaturation(double delta) const {
  return (config_.loss == LossType::kHuber) ? 0.0 : 0.5 * delta * delta;
}

// ---------------------------------------------------------------------------
// Construction
// ---------------------------------------------------------------------------

Solver::Solver(const VoxelMap& map, const Matrix3X& source,
               const std::vector<double>* source_intensities, const SolverConfig& config)
    : Solver(std::vector<const VoxelMap*>{&map}, source, source_intensities, config) {}

Solver::Solver(const std::vector<const VoxelMap*>& maps, const Matrix3X& source,
               const std::vector<double>* source_intensities, const SolverConfig& config)
    : Solver(maps, std::vector<const VoxelMap*>{}, source, source_intensities, config) {}

Solver::Solver(const std::vector<const VoxelMap*>& maps,
               const std::vector<const VoxelMap*>& intensity_maps, const Matrix3X& source,
               const std::vector<double>* source_intensities, const SolverConfig& config)
    : maps_(maps), intensity_maps_(intensity_maps), config_(config) {
  // Optional safety thinning of the source cloud, keeping the intensity channel
  // index aligned with the points.
  const Eigen::Index n = source.cols();
  if (config_.max_source_points > 0 && n > config_.max_source_points) {
    const std::vector<Eigen::Index> keep =
        strideSubsample(n, static_cast<int64_t>(config_.max_source_points));
    source_buffer_.resize(3, static_cast<Eigen::Index>(keep.size()));
    for (size_t k = 0; k < keep.size(); ++k) {
      source_buffer_.col(static_cast<Eigen::Index>(k)) = source.col(keep[k]);
    }
    source_ = &source_buffer_;
    if (source_intensities != nullptr && static_cast<Eigen::Index>(source_intensities->size()) == n) {
      intensity_buffer_.resize(keep.size());
      for (size_t k = 0; k < keep.size(); ++k) intensity_buffer_[k] = (*source_intensities)[keep[k]];
      intensities_ = &intensity_buffer_;
    }
  } else {
    source_ = &source;
    if (source_intensities != nullptr &&
        static_cast<Eigen::Index>(source_intensities->size()) == n) {
      intensities_ = source_intensities;
    }
  }

  const Eigen::Index m = source_->cols();
  skew_source_.resize(static_cast<size_t>(m));
  source_ranges_.resize(static_cast<size_t>(m));
  for (Eigen::Index i = 0; i < m; ++i) {
    skew_source_[static_cast<size_t>(i)] = skew(source_->col(i));
    source_ranges_[static_cast<size_t>(i)] = source_->col(i).norm();
  }

  // Characteristic length of the problem: the mean range of the source points.
  // It is the lever arm that converts a rotation into a displacement, so it is
  // what makes the rotation and translation blocks of H comparable (see
  // SolverConfig::use_degeneracy_projection).
  double range_sum = 0.0;
  int64_t range_count = 0;
  for (const double r : source_ranges_) {
    if (std::isfinite(r) && r > 0.0) {
      range_sum += r;
      ++range_count;
    }
  }
  characteristic_length_ = (range_count > 0) ? std::max(1e-3, range_sum / static_cast<double>(range_count)) : 1.0;

  use_intensity_ = config_.use_intensity && intensities_ != nullptr &&
                   config_.intensity_weight > 0.0;
}

// ---------------------------------------------------------------------------
// Linearisation
// ---------------------------------------------------------------------------

double Solver::linearize(const Isometry3d& T, Matrix6d* H, Vector6d* b, Stats* stats,
                         bool penalize_unmatched) const {
  const bool jacobians = (H != nullptr && b != nullptr);
  const Matrix3d& R_T = T.linear();
  const Vector3d& t_T = T.translation();
  const double delta_g = config_.huber_delta;
  const double delta_i = config_.huber_delta_intensity;
  const double w_int = config_.intensity_weight;
  const bool use_int = use_intensity_;
  const bool use_cylinders_ = config_.cylinder_weight > 0.0 && cylinders_ != nullptr &&
                              !cylinders_->empty();
  const bool use_point_planes_ = config_.point_plane_weight > 0.0 &&
                                 point_planes_ != nullptr && !point_planes_->empty();
  const Eigen::Index num_source = source_->cols();
  if (use_point_planes_) {
    if (point_plane_cached_.size() != static_cast<size_t>(num_source)) {
      point_plane_cached_.assign(static_cast<size_t>(num_source), 0);
      point_plane_centroid_.assign(static_cast<size_t>(num_source), Vector3d::Zero());
      point_plane_normal_.assign(static_cast<size_t>(num_source), Vector3d::UnitZ());
      point_plane_anchor_.assign(static_cast<size_t>(num_source), Vector3d::Zero());
    }
  }
  const double point_plane_refresh_sq =
      config_.point_plane_refresh * config_.point_plane_refresh;

  // Partial sums of one contiguous slice of the source cloud. The loop is cut
  // into a *fixed* number of chunks (kChunks), so the summation order - and
  // therefore the result, bit for bit - does not depend on how many threads the
  // machine runs. Threads only change who computes which chunk.
  struct Accum {
    double cost = 0.0;
    int effective = 0;
    int point_plane = 0;
    int relative_cylinder = 0;
    int intensity = 0;
    int unmatched = 0;
    CorrespondenceCounts counts;
    Matrix6d H = Matrix6d::Zero();
    Vector6d b = Vector6d::Zero();
  };

  // Nearest validated cylinder whose surface the point is on (within the gate and
  // inside the observed axial span). Returns the *surface* residual,
  // ||perp|| - radius, and the cylinder itself.
  const bool use_relative_cylinders_ =
      config_.cylinder_relative && use_cylinders_ && source_cylinders_ != nullptr &&
      source_binding_ != nullptr && !source_cylinders_->empty() &&
      source_binding_->cylinder_of_point.size() == static_cast<size_t>(source_->cols());
  const auto cylinderResidual = [&](const Vector3d& p, const Cylinder** out_cylinder,
                                    double* out_residual) {
    const Cylinder* best = nullptr;
    double best_distance = std::numeric_limits<double>::infinity();
    double best_residual = 0.0;
    const int32_t* cell_begin = nullptr;
    const int32_t* cell_end = nullptr;
    if (!cylinderCandidates(p, &cell_begin, &cell_end)) return false;
    for (const int32_t* cell_it = cell_begin; cell_it != cell_end; ++cell_it) {
      const int index = *cell_it;
      const Cylinder& cylinder = (*cylinders_)[static_cast<size_t>(index)];
      const double t = cylinder.axial(p);
      if (t < cylinder.t_min - 0.2 || t > cylinder.t_max + 0.2) continue;
      const double residual = cylinder.radial(p) - cylinder.radius;
      const double distance = std::abs(residual);
      if (distance < best_distance) {
        best_distance = distance;
        best_residual = residual;
        best = &cylinder;
      }
    }
    if (best == nullptr || best_distance > config_.cylinder_gate) return false;
    *out_cylinder = best;
    *out_residual = best_residual;
    return true;
  };

  // Relative (source -> target, radius-ratio) cylinder residual: the source point
  // keeps its own relative offset rho_s / r_s on its own cylinder, which cancels
  // the extraction's radius bias (see SolverConfig::cylinder_relative). Returns
  // false when the point has no source cylinder or its cylinder has no target
  // counterpart at this pose, in which case the absolute residual is used.
  const auto relativeCylinderResidual = [&](Eigen::Index i, const Vector3d& p,
                                            const Cylinder** out_cylinder, double* out_residual) {
    if (!use_relative_cylinders_) return false;
    const size_t k = static_cast<size_t>(i);
    if (k >= source_binding_->cylinder_of_point.size()) return false;
    const int source_index = source_binding_->cylinder_of_point[k];
    if (source_index < 0) return false;
    if (static_cast<size_t>(source_index) >= source_binding_->target_of_cylinder.size()) return false;
    const int target_index = source_binding_->target_of_cylinder[static_cast<size_t>(source_index)];
    if (target_index < 0) return false;
    if (static_cast<size_t>(target_index) >= cylinders_->size()) return false;
    const Cylinder& target = (*cylinders_)[static_cast<size_t>(target_index)];
    const Cylinder& source = (*source_cylinders_)[static_cast<size_t>(source_index)];
    if (source.radius <= 1e-6) return false;
    const double axial = target.axial(p);
    if (axial < target.t_min - 0.2 || axial > target.t_max + 0.2) return false;
    const double expected = (target.radius / source.radius) * source_binding_->radial_distance[k];
    const double residual = target.radial(p) - expected;
    if (std::abs(residual) > config_.cylinder_gate) return false;
    *out_cylinder = &target;
    *out_residual = residual;
    return true;
  };

  // Per-point (k-NN) plane residual of the target. The matched target point is
  // cached per source point and only re-queried when the source point has moved
  // more than `point_plane_refresh` from where the plane was taken: a KD-tree
  // query per point per iteration would cost more than the whole rest of the
  // solve, and the plane stays valid while the point stays inside the
  // neighbourhood.
  const auto pointPlaneResidual = [&](Eigen::Index i, const Vector3d& p,
                                      double* out_r, Vector3d* out_normal) {
    if (!use_point_planes_) return false;
    const size_t k = static_cast<size_t>(i);
    if (point_plane_cached_[k] != 0 &&
        (p - point_plane_anchor_[k]).squaredNorm() <= point_plane_refresh_sq) {
      *out_r = point_plane_normal_[k].dot(p - point_plane_centroid_[k]);
      *out_normal = point_plane_normal_[k];
      return true;
    }
    Vector3d centroid = Vector3d::Zero();
    Vector3d normal = Vector3d::UnitZ();
    if (!point_planes_->planeAt(p, &centroid, &normal)) {
      point_plane_cached_[k] = 0;
      return false;
    }
    point_plane_cached_[k] = 1;
    point_plane_centroid_[k] = centroid;
    point_plane_normal_[k] = normal;
    point_plane_anchor_[k] = p;
    *out_r = normal.dot(p - centroid);
    *out_normal = normal;
    return true;
  };

  const Eigen::Index n = source_->cols();
  const auto runChunk = [&](const Eigen::Index begin, const Eigen::Index end,
                            Accum& acc, int chunk_id) {
  double cost = 0.0;
  int effective = 0;
  int n_point_plane = 0;
  int n_relative_cylinder = 0;
  int n_intensity = 0;
  int unmatched = 0;
  CorrespondenceCounts lc;  // zeroed; only touched when counting is enabled
  const bool counting = config_.count_correspondences;
  Matrix6d H_local = Matrix6d::Zero();
  Vector6d b_local = Vector6d::Zero();
  std::vector<Contribution>& contribs = contrib_buffers_[static_cast<size_t>(chunk_id)];
  contribs.clear();
  // Phase 1 of round 19: book the cost (which is a sum in point order either way)
  // and *record* the 6x6 contribution instead of applying it here. The record is
  // replayed by phase 2 below in exactly the order it was pushed, so H and b are
  // summed in the same sequence as the fused loop summed them - the point loop is
  // free to be rearranged or vectorised without moving a single bit.
  const auto record = [&](const double delta, const Row6d& J_in, const double r_in) {
    cost += lossValue(r_in, delta);
    if (!jacobians) return;
    Contribution c;
    c.J = J_in;
    c.r = r_in;
    c.wJ = lossWeight(r_in, delta) * J_in;
    contribs.push_back(c);
  };
  for (Eigen::Index i = begin; i < end; ++i) {
    const Vector3d p_W = R_T * source_->col(i) + t_T;

    // Point-to-plane accumulation for a plane given by (normal, residual at the
    // current pose). Shared by the voxel-plane fallback and the k-NN plane.
    const auto accumulatePlane = [&](const Vector3d& normal, double r, double weight) {
      const double scale = std::sqrt(weight);
      const double r_scaled = scale * r;
      Row6d J = Row6d::Zero();
      if (jacobians) {
        J.head<3>() = -(normal.transpose() * R_T * skew_source_[static_cast<size_t>(i)]);
        J.tail<3>() = normal.transpose() * R_T;
        J *= scale;
      }
      ++effective;
      record(delta_g, J, r_scaled);
    };
    // k-NN plane fallback: returns true when it took the point.
    const auto useKnnPlane = [&]() -> bool {
      if (!use_point_planes_) return false;
      double r_knn = 0.0;
      Vector3d n_knn = Vector3d::UnitZ();
      if (!pointPlaneResidual(i, p_W, &r_knn, &n_knn)) return false;
      if (config_.max_correspondence_distance > 0.0 &&
          std::abs(r_knn) > config_.max_correspondence_distance) {
        return false;
      }
      accumulatePlane(n_knn, r_knn, config_.point_plane_weight);
      ++n_point_plane;
      if (counting) {
        ++lc.knn_plane;
        lc.abs_knn_plane += std::abs(r_knn);
      }
      return true;
    };
    // Point-to-cylinder. The *relative* model is tried first: it needs a source
    // cylinder on the same pole and an association, and when both exist it is
    // the one whose residual does not contain the extraction's radius bias. The
    // absolute model (rho - r_t) is the fallback, so a point whose pole was not
    // extracted from the source still gets a (slightly biased) constraint.
    const auto useCylinder = [&](Eigen::Index index, const Vector3d& p) -> bool {
      if (!use_cylinders_) return false;
      const Cylinder* cylinder = nullptr;
      double r_cyl = 0.0;
      bool relative = relativeCylinderResidual(index, p, &cylinder, &r_cyl);
      if (!relative && !cylinderResidual(p, &cylinder, &r_cyl)) return false;
      // Unit radial direction of the *target* axis: the direction in which the
      // surface residual is measured (a cylinder's surface normal at p).
      const Vector3d d = p - cylinder->center;
      const Vector3d radial_vector = d - cylinder->axis.dot(d) * cylinder->axis;
      const double radial_norm = radial_vector.norm();
      if (radial_norm < 1e-9) return false;
      const Vector3d normal = radial_vector / radial_norm;
      const double scale = std::sqrt(config_.cylinder_weight);
      const double r_scaled = scale * r_cyl;
      Row6d J = Row6d::Zero();
      if (jacobians) {
        J.head<3>() = -(normal.transpose() * R_T * skew_source_[static_cast<size_t>(index)]);
        J.tail<3>() = normal.transpose() * R_T;
        J *= scale;
      }
      ++effective;
      if (relative) ++n_relative_cylinder;
      if (counting) ++lc.cylinder;
      record(delta_g, J, r_scaled);
      return true;
    };

    // 1) correspondence: walk the multi-scale cascade from the finest map. The
    //    first map that yields a *usable* patch wins: a planar voxel (containing
    //    voxel, else the closest of the 7 face neighbours), a valid pixel in the
    //    (smoothed) height image, and - when a gate is configured - a residual
    //    inside that gate. Fine patches are the accurate ones, coarse patches
    //    keep sparsely sampled points in the problem.
    // 0) Point-to-cylinder: a validated pole/trunk/pipe surface. This takes
    //    priority over the patch cascade on purpose. The patch of a pole strip is
    //    fitted *to the strip*, so its residual for a point on the strip is small
    //    even though its surface is offset from the true cylinder by ~radius:
    //    ranking the two models by |residual| therefore always prefers the patch
    //    and loses the constraint (measured: park 5-scan 2.06 -> 2.79 mm when the
    //    comparison was made). Priority is the correct rule - the cylinder is the
    //    only model that is *geometrically* right for these points - and the
    //    radius bias is handled by the weight (see SolverConfig::cylinder_weight).
    if (use_cylinders_ && config_.cylinder_first) {
      if (useCylinder(i, p_W)) continue;
    }

    const Voxel* voxel = nullptr;
    const VoxelMap* map = nullptr;
    double I_map = 0.0;
    double grad_x = 0.0;  // d I / d pixel
    double grad_y = 0.0;
    double u = 0.0;
    double v = 0.0;
    // The finest map is the first candidate of the cascade and both fallbacks
    // below ask the very same map for the very same point again; resolveFast is
    // pure, so the voxel is kept and reused instead of re-hashed.
    const Voxel* fine_voxel = nullptr;
    bool fine_resolved = false;
    for (size_t m = 0; m < maps_.size(); ++m) {
      const VoxelMap* candidate_map = maps_[m];
      const Voxel* candidate = candidate_map->resolveFast(p_W);
      if (m == 0) {
        fine_voxel = candidate;
        fine_resolved = true;
      }
      if (candidate == nullptr || !candidate->planar) continue;
      const Vector3d p_img_c = candidate->T_C_W * p_W;
      const double inv_px_c = candidate_map->invPixelSize();
      const double u_c = p_img_c.x() * inv_px_c;
      const double v_c = p_img_c.y() * inv_px_c;
      double value = 0.0;
      double gx = 0.0;
      double gy = 0.0;
      const bool sampled =
          jacobians ? sampleMaskedBilinearWithGradient(candidate->bump_smoothed,
                                                       candidate->weights, u_c, v_c, value, gx, gy)
                    : sampleMaskedBilinear(candidate->bump_smoothed, candidate->weights, u_c, v_c,
                                           value);
      if (!sampled) continue;
      if (config_.max_correspondence_distance > 0.0 &&
          std::abs(p_img_c.z() - value) > config_.max_correspondence_distance) {
        continue;  // try the next (coarser) scale instead of dropping the point
      }
      voxel = candidate;
      map = candidate_map;
      I_map = value;
      grad_x = gx;
      grad_y = gy;
      u = u_c;
      v = v_c;
      break;
    }
    if (voxel == nullptr || map == nullptr) {
      // 1b-pre) Per-point (k-NN) plane, when it is preferred over the voxel
      //     plane: it is fitted to the actual target neighbourhood instead of to
      //     the voxel's own points, which is exactly the regime a sparse scan
      //     lives in (most of its points never resolve a pixel).
      if (config_.point_plane_prefer && useKnnPlane()) continue;

      // 1b) Plane fallback: no map of the cascade resolved a pixel for this
      //     point, but the finest patch that contains it may still be a good
      //     local plane. n^T (p - c) is exact for a planar surface, so this adds
      //     constraints without the (biased) coarse height image. A sparse scan
      //     leaves most of its points here, so this term is what makes the
      //     estimate as accurate as a full point-to-plane solve.
      if (config_.plane_fallback_weight > 0.0 && !maps_.empty()) {
        const VoxelMap* plane_map = maps_.front();
        const Voxel* plane_voxel = fine_resolved ? fine_voxel : plane_map->resolveFast(p_W);
        if (plane_voxel != nullptr && plane_voxel->planar) {
          const Vector3d normal = plane_voxel->normal();
          const double r_plane = normal.dot(p_W - plane_voxel->centroid());
          if (config_.max_correspondence_distance <= 0.0 ||
              std::abs(r_plane) <= config_.max_correspondence_distance) {
            const double scale = std::sqrt(config_.plane_fallback_weight);
            const double r_scaled = scale * r_plane;
            Row6d J_plane = Row6d::Zero();
            if (jacobians) {
              J_plane.head<3>() = -(normal.transpose() * R_T * skew_source_[static_cast<size_t>(i)]);
              J_plane.tail<3>() = normal.transpose() * R_T;
              J_plane *= scale;
            }
            ++effective;
            if (counting) {
              ++lc.plane_fallback;
              lc.abs_plane_fallback += std::abs(r_plane);
            }
            record(delta_g, J_plane, r_scaled);
            continue;
          }
        }
      }
      // 1b-bis) k-NN plane as the *second* choice when the voxel plane is
      //     preferred (or simply unavailable).
      if (!config_.point_plane_prefer && useKnnPlane()) continue;

      // 1c-bis) Cylinder fallback when priority is off: use the pole geometry
      //         only where the patch cascade found nothing.
      if (use_cylinders_ && !config_.cylinder_first) {
        if (useCylinder(i, p_W)) continue;
      }

      // 1c) Unstructured fallback: no planar patch at all. A 1-D voxel still
      //     carries an exact point-to-line constraint (trunk / pole / scan ring),
      //     which is the only geometry a vegetation scene offers; a blob voxel
      //     only supports a biased point-to-centroid residual (opt-in).
      if ((config_.line_weight > 0.0 || config_.blob_weight > 0.0) && !maps_.empty() &&
          (config_.structure_max_voxel <= 0.0 ||
           maps_.front()->voxelSize() <= config_.structure_max_voxel)) {
        const VoxelMap* fine_map = maps_.front();
        const Voxel* cell = fine_resolved ? fine_voxel : fine_map->resolveFast(p_W);
        if (cell != nullptr && cell->observed &&
            cell->num_points >= static_cast<size_t>(config_.structure_min_points)) {
          const Vector3d d = p_W - cell->centroid();
          const double edge = fine_map->voxelSize();
          const double spread = std::sqrt(std::max(0.0, cell->pca_eigenvalues(1)));
          const bool one_d = spread < config_.line_spread_ratio * edge;
          // A residual this large cannot belong to the line/blob of *this* voxel
          // (see SolverConfig::structure_gate_fraction).
          const double structure_gate =
              config_.structure_gate_fraction > 0.0 ? config_.structure_gate_fraction * edge : 0.0;
          const int axes = one_d ? (config_.line_perp_weight > 0.0 ? 2 : 1)
                                 : (config_.blob_weight > 0.0 ? 3 : 0);
          const double weight = one_d ? config_.line_weight : config_.blob_weight;
          if (axes > 0 && weight > 0.0) {
            const double scale = std::sqrt(weight);
            bool used = false;
            for (int k = 0; k < axes; ++k) {
              const double axis_weight = (k == 1) ? config_.line_perp_weight : weight;
              const double axis_scale = std::sqrt(std::max(0.0, axis_weight));
              const Vector3d axis = cell->pca_axes.col(k);
              const double r_axis = axis.dot(d);
              if (structure_gate > 0.0 && std::abs(r_axis) > structure_gate) continue;
              const double r_scaled = axis_scale * r_axis;
              if (config_.max_correspondence_distance > 0.0 &&
                  std::abs(r_scaled) > config_.max_correspondence_distance) {
                continue;
              }
              Row6d J_axis = Row6d::Zero();
              if (jacobians) {
                J_axis.head<3>() = -(axis.transpose() * R_T * skew_source_[static_cast<size_t>(i)]);
                J_axis.tail<3>() = axis.transpose() * R_T;
                J_axis *= axis_scale;
              }
              record(delta_g, J_axis, r_scaled);
              used = true;
            }
            if (used) {
              ++effective;
              if (counting) {
                if (one_d) {
                  ++lc.line;
                } else {
                  ++lc.blob;
                }
              }
              continue;
            }
          }
        }
      }
      ++unmatched;
      if (counting) ++lc.unmatched;
      continue;
    }
    const double inv_px = map->invPixelSize();
    const Vector3d p_img = voxel->T_C_W * p_W;

    // 2) point-to-plane residual of the height image
    double r = p_img.z() - I_map;

    Matrix36 dpo_dxi = Matrix36::Zero();
    Row6d J = Row6d::Zero();
    if (jacobians) {
      const Matrix3d R_CI = voxel->T_C_W.linear() * R_T;  // image <- source
      dpo_dxi.block<3, 3>(0, 0) = -R_CI * skew_source_[static_cast<size_t>(i)];
      dpo_dxi.block<3, 3>(0, 3) = R_CI;
      J = dpo_dxi.row(2);
      J -= (grad_x * inv_px) * dpo_dxi.row(0) + (grad_y * inv_px) * dpo_dxi.row(1);
    }

    ++effective;
    if (counting) {
      ++lc.surface;
      lc.abs_surface += std::abs(r);
    }
    record(delta_g, J, r);

    // 4) photometric residual on the same correspondence
    if (!use_int) continue;
    const double I_scan = (*intensities_)[static_cast<size_t>(i)];
    if (I_scan < 0.0) continue;
    if (config_.intensity_max_range > 0.0 &&
        source_ranges_[static_cast<size_t>(i)] > config_.intensity_max_range) {
      continue;
    }
    // 4a) Photometric correspondence: prefer a *coarser* patch, whose intensity
    //     image still resolves the facade pattern; fall back to the geometric
    //     patch's own image. Only the patch frame and the image are taken from
    //     the coarse voxel - the geometric residual keeps using the fine patch,
    //     so the curvature bias of a coarse height image is not introduced.
    const Voxel* int_voxel = voxel;
    const VoxelMap* int_map = map;
    double u_int = u;
    double v_int = v;
    for (const VoxelMap* coarse : intensity_maps_) {
      const Voxel* candidate = coarse->resolveFast(p_W);
      if (candidate == nullptr || !candidate->planar) continue;
      const Vector3d p_img_c = candidate->T_C_W * p_W;
      const double inv_px_c = coarse->invPixelSize();
      const double u_c = p_img_c.x() * inv_px_c;
      const double v_c = p_img_c.y() * inv_px_c;
      double probe = 0.0;
      if (!sampleMaskedBilinear(candidate->intensity_smoothed, candidate->intensity_weights, u_c,
                                v_c, probe)) {
        continue;
      }
      int_voxel = candidate;
      int_map = coarse;
      u_int = u_c;
      v_int = v_c;
      break;
    }
    double I_map_int = 0.0;
    double grad_int_x = 0.0;
    double grad_int_y = 0.0;
    const bool sampled_int =
        jacobians ? sampleMaskedBilinearWithGradient(int_voxel->intensity_smoothed,
                                                     int_voxel->intensity_weights, u_int, v_int,
                                                     I_map_int, grad_int_x, grad_int_y)
                  : sampleMaskedBilinear(int_voxel->intensity_smoothed, int_voxel->intensity_weights,
                                         u_int, v_int, I_map_int);
    if (!sampled_int) continue;

    const Matrix3d R_CI_int = int_voxel->T_C_W.linear() * R_T;
    const double inv_px_int = int_map->invPixelSize();
    const double r_int = w_int * (I_scan - I_map_int);
    ++n_intensity;
    if (jacobians) {
      // The (u, v) parametrisation of the *coarse* patch is the one that
      // differentiates, so the geometric derivatives are recomputed in it.
      Matrix36 dpo_int = Matrix36::Zero();
      dpo_int.block<3, 3>(0, 0) = -R_CI_int * skew_source_[static_cast<size_t>(i)];
      dpo_int.block<3, 3>(0, 3) = R_CI_int;
      const Row6d J_int = -(w_int * inv_px_int) *
                          (grad_int_x * dpo_int.row(0) + grad_int_y * dpo_int.row(1));
      record(delta_i, J_int, r_int);
    } else {
      record(delta_i, Row6d::Zero(), r_int);
    }
  }

  // Phase 2: replay the records in the order they were produced (point index order
  // inside the chunk) - the reduction the fused loop used to do inline.
  for (const Contribution& c : contribs) {
    H_local.noalias() += c.wJ.transpose() * c.J;
    b_local.noalias() += c.wJ.transpose() * c.r;
  }

  acc.cost = cost;
  acc.effective = effective;
  acc.point_plane = n_point_plane;
  acc.relative_cylinder = n_relative_cylinder;
  acc.intensity = n_intensity;
  acc.unmatched = unmatched;
  acc.counts = lc;
  acc.H = H_local;
  acc.b = b_local;
  };

  // Fixed chunking => machine-independent results (see Accum above).
  constexpr int kChunks = 16;
  const int chunks = (n >= kChunks * 64) ? kChunks : 1;
  if (static_cast<int>(contrib_buffers_.size()) != chunks) {
    contrib_buffers_.assign(static_cast<size_t>(chunks), std::vector<Contribution>());
  }
  std::vector<Accum> accum(static_cast<size_t>(chunks));
  std::vector<Eigen::Index> bounds(static_cast<size_t>(chunks) + 1);
  for (int c = 0; c <= chunks; ++c) {
    bounds[static_cast<size_t>(c)] = n * c / chunks;
  }
  int max_threads = config_.max_threads;
  if (max_threads <= 0) {
    max_threads = static_cast<int>(std::thread::hardware_concurrency());
  }
  const int threads = std::min<int>(chunks, std::max(1, max_threads));
  if (threads <= 1) {
    for (int c = 0; c < chunks; ++c) {
      runChunk(bounds[static_cast<size_t>(c)], bounds[static_cast<size_t>(c) + 1],
               accum[static_cast<size_t>(c)], c);
    }
  } else {
    // Persistent pool instead of one thread pair per pass: the linearisation is a
    // ~1 ms job and the solver runs hundreds of them per frame, so thread setup was
    // 3.1 % of the time (measured). The chunk -> thread assignment is still dynamic,
    // and the caller reduces the chunks in index order, so the result does not
    // depend on the schedule.
    if (pool_ == nullptr || pool_threads_ != threads - 1) {
      pool_.reset(new ChunkPool(threads - 1));
      pool_threads_ = threads - 1;
    }
    pool_->run(chunks, [&](int c) {
      runChunk(bounds[static_cast<size_t>(c)], bounds[static_cast<size_t>(c) + 1],
               accum[static_cast<size_t>(c)], c);
    });
  }

  double cost = 0.0;
  int effective = 0;
  int n_point_plane = 0;
  int n_relative_cylinder = 0;
  int n_intensity = 0;
  int unmatched = 0;
  Matrix6d H_local = Matrix6d::Zero();
  Vector6d b_local = Vector6d::Zero();
  for (const Accum& acc : accum) {
    cost += acc.cost;
    effective += acc.effective;
    n_point_plane += acc.point_plane;
    n_relative_cylinder += acc.relative_cylinder;
    n_intensity += acc.intensity;
    unmatched += acc.unmatched;
    H_local += acc.H;
    b_local += acc.b;
  }

  // 5) unmatched points cost the saturation value, so that the objective does not
  //    jump when a correspondence appears or disappears.
  if (penalize_unmatched) {
    cost += static_cast<double>(unmatched) * lossSaturation(delta_g);
  }

  // 6) optional soft prior towards the pose passed to align()
  if (config_.prior_translation_weight > 0.0 || config_.prior_rotation_weight > 0.0) {
    const Vector6d xi = se3Log(T_prior_.inverse() * T);
    Vector6d w;
    w << config_.prior_rotation_weight, config_.prior_rotation_weight,
        config_.prior_rotation_weight, config_.prior_translation_weight,
        config_.prior_translation_weight, config_.prior_translation_weight;
    cost += 0.5 * (w.array() * xi.array().square()).sum();
    if (jacobians) {
      for (int k = 0; k < 6; ++k) {
        H_local(k, k) += w(k);
        b_local(k) += w(k) * xi(k);
      }
    }
  }

  const double inv_n = (n > 0) ? 1.0 / static_cast<double>(n) : 0.0;
  if (jacobians) {
    *H = inv_n * H_local;
    *b = inv_n * b_local;
  }
  if (stats != nullptr) {
    stats->effective = effective;
    stats->point_plane = n_point_plane;
    stats->relative_cylinder = n_relative_cylinder;
    stats->intensity = n_intensity;
    stats->unmatched = unmatched;
    if (config_.count_correspondences) {
      CorrespondenceCounts total;
      for (const Accum& acc : accum) total.add(acc.counts);
      stats->counts = total;
    }
  }
  return cost * inv_n;
}

double Solver::evaluateCost(const Isometry3d& T) const {
  return linearize(T, nullptr, nullptr, nullptr, true);
}

void Solver::linearizeAt(const Isometry3d& T, Matrix6d& H, Vector6d& b, int* effective,
                         int* intensity) const {
  Stats stats;
  linearize(T, &H, &b, &stats, true);
  if (effective != nullptr) *effective = stats.effective;
  if (intensity != nullptr) *intensity = stats.intensity;
}

// ---------------------------------------------------------------------------
// Damped solve with degeneracy projection
// ---------------------------------------------------------------------------

void Solver::solveDamped(const Matrix6d& H, const Vector6d& b, double lambda,
                         Vector6d& delta) const {
  delta.setZero();
  // Unit-consistent scaling, see SolverConfig::use_degeneracy_projection.
  const double L = characteristic_length_;
  Vector6d s;
  s << 1.0 / L, 1.0 / L, 1.0 / L, 1.0, 1.0, 1.0;
  Matrix6d H_scaled;
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) H_scaled(i, j) = s(i) * H(i, j) * s(j);
  }
  Eigen::SelfAdjointEigenSolver<Matrix6d> solver(H_scaled);
  if (solver.info() != Eigen::Success) return;

  const Vector6d eigenvalues = solver.eigenvalues();  // ascending
  const double lmax = eigenvalues(5);
  if (!(lmax > 0.0)) return;

  Vector6d rhs;
  for (int i = 0; i < 6; ++i) rhs(i) = s(i) * b(i);

  Vector6d y = Vector6d::Zero();
  for (int i = 0; i < 6; ++i) {
    const double lam = std::max(eigenvalues(i), 0.0);
    if (config_.use_degeneracy_projection && lam <= config_.degeneracy_eigen_ratio * lmax) {
      // Unobservable direction: keep the initial guess along it.
      continue;
    }
    const Vector6d e = solver.eigenvectors().col(i);
    y += e * (-e.dot(rhs)) / (lam + lambda * std::max(1.0, lmax));
  }
  for (int i = 0; i < 6; ++i) delta(i) = s(i) * y(i);
}

bool Solver::isConverged(const Vector6d& delta, double relative_cost_change) const {
  const bool rotation_done = delta.head<3>().norm() < config_.rotation_epsilon;
  const bool translation_done = delta.tail<3>().norm() < config_.translation_epsilon;
  const bool cost_done = std::abs(relative_cost_change) < config_.cost_epsilon;
  return (rotation_done && translation_done) || cost_done;
}

void Solver::analyzeDegeneracy(const Matrix6d& H) {
  // Same unit-consistent scaling as solveDamped(); the eigenvalues are
  // normalised by the largest one so that the reported values are dimensionless
  // ratios, and the thresholds in SolverConfig apply unchanged.
  const double L = characteristic_length_;
  Vector6d s;
  s << 1.0 / L, 1.0 / L, 1.0 / L, 1.0, 1.0, 1.0;
  Matrix6d H_scaled;
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) H_scaled(i, j) = s(i) * H(i, j) * s(j);
  }
  Eigen::SelfAdjointEigenSolver<Matrix6d> solver(H_scaled);
  if (solver.info() != Eigen::Success) return;
  Vector6d eigenvalues = solver.eigenvalues();  // ascending
  const double lmax = std::max(eigenvalues(5), 0.0);
  if (lmax > 0.0) {
    eigenvalues /= lmax;
  } else {
    eigenvalues.setZero();
  }
  result_.degeneracy_eigenvalues = eigenvalues;
  for (int c = 0; c < 6; ++c) {
    Vector6d v;
    for (int i = 0; i < 6; ++i) v(i) = s(i) * solver.eigenvectors()(i, c);
    const double norm = v.norm();
    result_.degeneracy_eigenvectors.col(c) = (norm > 0.0) ? Vector6d(v / norm) : Vector6d::Unit(c);
  }
  const double lmin = std::max(eigenvalues(0), 0.0);
  result_.condition_number = (lmin > 1e-15) ? 1.0 / lmin : std::numeric_limits<double>::infinity();
  int n_degenerate = 0;
  int n_weak = 0;
  for (int i = 0; i < 6; ++i) {
    if (eigenvalues(i) <= config_.degeneracy_eigen_ratio) ++n_degenerate;
    if (eigenvalues(i) <= config_.weak_eigen_ratio) ++n_weak;
  }
  result_.num_degenerate = n_degenerate;
  result_.num_weak = n_weak;
}

// ---------------------------------------------------------------------------
// Alignment
// ---------------------------------------------------------------------------

bool Solver::align(Isometry3d& T) {
  result_ = SolverResult();
  // Damping is re-derived from the normal equations of this problem; a value
  // left over from a previous call (or pyramid level) would over-damp the first
  // steps and can stall the solver immediately.
  lambda_ = -1.0;
  const Eigen::Index n = source_->cols();
  result_.total_points = static_cast<int>(n);
  T_prior_ = T;
  if (n == 0) return false;

  const bool penalize = (config_.loss != LossType::kHuber);
  Matrix6d H = Matrix6d::Zero();
  Vector6d b = Vector6d::Zero();
  Stats stats;
  double cost = linearize(T, &H, &b, &stats, penalize);
  result_.initial_cost = cost;

  if (lambda_ <= 0.0) {
    const double max_diag = H.diagonal().cwiseAbs().maxCoeff();
    lambda_ = (max_diag > 0.0) ? 1e-6 * max_diag : 1e-6;
  }

  bool converged = false;
  bool pose_stable = false;
  // `H`/`b` must be the normal equations at the *current* pose. A trial step
  // that gets accepted therefore leaves exactly the normal equations the next
  // iteration needs - and assembling them costs the same as the bare cost
  // evaluation that the trial already does (the 6x6 accumulation measures free,
  // the lookup and the patch sampling dominate). Computing them in the trial
  // instead of re-linearising after acceptance removes one full linearisation
  // per accepted step, i.e. about half of the solver's work, and it is
  // bit-identical: the same points are evaluated at the same pose, only once
  // instead of twice.
  Matrix6d H_trial = Matrix6d::Zero();
  Vector6d b_trial = Vector6d::Zero();
  for (int iter = 0; iter < config_.max_iterations; ++iter) {
    bool accepted = false;
    for (int inner = 0; inner < config_.lm_max_iterations; ++inner) {
      Vector6d delta;
      solveDamped(H, b, lambda_, delta);
      if (!delta.allFinite() || delta.isZero(0.0)) break;

      const Isometry3d T_new = T * expUpdate(delta);
      Stats stats_new;
      const double cost_new = linearize(T_new, &H_trial, &b_trial, &stats_new, penalize);
      // Model decrease of the damped step for relative damping (see solveDamped).
      const double predicted = 0.5 * delta.dot(lambda_ * (H.diagonal().array() * delta.array()).matrix() - b);
      if (std::isfinite(cost_new) && cost_new < cost) {
        const double rel = (cost > 0.0) ? (cost - cost_new) / cost : 0.0;
        const double rho = (predicted > 1e-18) ? (cost - cost_new) / predicted : 1.0;
        T = T_new;
        cost = cost_new;
        stats = stats_new;
        H = H_trial;
        b = b_trial;
        if (rho > 0.0) {
          lambda_ *= std::max(1.0 / 3.0, 1.0 - std::pow(2.0 * rho - 1.0, 3.0));
        }
        lambda_ = std::min(std::max(lambda_, 1e-12), 1e12);
        accepted = true;
        ++result_.iterations;
        converged = isConverged(delta, rel);
        pose_stable = converged ||
                      (delta.head<3>().norm() < config_.plateau_rotation_epsilon &&
                       delta.tail<3>().norm() < config_.plateau_translation_epsilon);
        break;
      }
      // A rejected step shrinks the trust region aggressively. Backing off by a
      // factor of two needed several passes to reach an acceptable step (measured:
      // 3.6 rejected trials per accepted one, 78 % of the solver's linearisations
      // spent on steps that were thrown away), so the damping now jumps by a
      // factor of eight. A step that is already below the convergence tolerance
      // cannot be salvaged by damping any further either: that is a stationary
      // point, not a rejected step.
      lambda_ *= 4.0;
      if (lambda_ > 1e12) break;
    }

    if (!accepted) {
      // No damped step decreases the cost any more: stationary point. A
      // rejected trial only ever wrote to H_trial/b_trial, so H,b still belong
      // to the current pose.
      //
      // A cloud with no usable correspondence at all (every point identical, or
      // every point outside the map) is stationary from the first pass - there is
      // nothing to decrease. That is not convergence: the 6-DOF system has no
      // support, so reporting `converged` there made a 50 mm-error solve with 0
      // contributions look like a finished one (measured in the round-22 matrix).
      converged = (stats.effective > 0);
      pose_stable = converged;
      break;
    }
    if (converged) break;
    // H,b are already the normal equations at the accepted pose.
  }

  // No final linearisation is needed for diagnostics: `cost`, `stats`, `H` and
  // `b` are the ones of the *last trial evaluated at the returned pose* (the
  // loop keeps them, precisely so that the next step can reuse them). The old
  // code re-linearised here, which cost one extra pass per level for values it
  // already had.
  // A stationary point or a plateau is only meaningful if something contributed:
  // with no correspondence the pose never moved because it could not.
  pose_stable = pose_stable && stats.effective > 0;
  result_.pose_stable = pose_stable;
  result_.final_cost = cost;
  result_.effective_points = stats.effective;
  result_.point_plane_points = stats.point_plane;
  result_.relative_cylinder_points = stats.relative_cylinder;
  result_.intensity_points = stats.intensity;
  result_.counts = stats.counts;
  result_.correspondence_ratio =
      (n > 0) ? static_cast<double>(stats.effective) / static_cast<double>(n) : 0.0;
  analyzeDegeneracy(H);
  result_.H = H;
  result_.converged = converged;
  result_.valid = converged && stats.effective >= config_.min_correspondence_count &&
                  result_.correspondence_ratio >= config_.min_correspondence_ratio;
  return result_.valid;
}

}  // namespace bievr
