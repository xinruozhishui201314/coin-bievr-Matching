// SPDX-License-Identifier: BSD-3-Clause
//
// Implementation of the BIEVR registration pipeline. See bievr_pipeline.h.

#include "pcl_bievr/bievr_pipeline.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <unordered_map>

namespace bievr {

namespace {

// ---------------------------------------------------------------------------
// Deterministic grid thinning
// ---------------------------------------------------------------------------
// One representative point per cell (the one closest to the cell centre, so the
// result does not depend on the input order), emitted in cell-key order. Used to
// build the source samples of the pyramid and the hypothesis-scoring subsample.
// The intensity is carried along so that the photometric residual stays
// consistent with the geometric one.

constexpr int64_t kCellBias = int64_t(1) << 20;
constexpr int64_t kCellSpan = int64_t(1) << 21;

inline int64_t packCell(int64_t x, int64_t y, int64_t z) {
  return (x + kCellBias) | ((y + kCellBias) << 21) | ((z + kCellBias) << 42);
}

struct ThinEntry {
  Eigen::Index index = 0;
  double dist2 = 0.0;
};

void gridThin(const Matrix3X& in, const std::vector<double>* in_intensity, double leaf,
              int64_t max_points, Matrix3X& out, std::vector<double>* out_intensity) {
  out.resize(3, 0);
  if (out_intensity != nullptr) out_intensity->clear();
  if (in.cols() == 0) return;
  if (!(leaf > 0.0) || !std::isfinite(leaf)) {
    out = in;
    if (out_intensity != nullptr && in_intensity != nullptr) *out_intensity = *in_intensity;
    return;
  }
  const double inv = 1.0 / leaf;
  std::unordered_map<int64_t, ThinEntry> cells;
  cells.max_load_factor(0.7f);
  cells.reserve(static_cast<size_t>(in.cols()));
  for (Eigen::Index i = 0; i < in.cols(); ++i) {
    const Vector3d p = in.col(i);
    if (!p.allFinite()) continue;
    const int64_t ix = static_cast<int64_t>(std::floor(p.x() * inv));
    const int64_t iy = static_cast<int64_t>(std::floor(p.y() * inv));
    const int64_t iz = static_cast<int64_t>(std::floor(p.z() * inv));
    if (ix <= -kCellBias || ix >= kCellBias || iy <= -kCellBias || iy >= kCellBias ||
        iz <= -kCellBias || iz >= kCellBias) {
      continue;  // outside the representable window
    }
    const Vector3d centre((static_cast<double>(ix) + 0.5) * leaf,
                          (static_cast<double>(iy) + 0.5) * leaf,
                          (static_cast<double>(iz) + 0.5) * leaf);
    const double d2 = (p - centre).squaredNorm();
    const int64_t key = packCell(ix, iy, iz);
    auto it = cells.find(key);
    if (it == cells.end()) {
      cells.emplace(key, ThinEntry{i, d2});
    } else if (d2 < it->second.dist2) {
      it->second = ThinEntry{i, d2};
    }
  }
  std::vector<int64_t> keys;
  keys.reserve(cells.size());
  for (const auto& kv : cells) keys.push_back(kv.first);
  std::sort(keys.begin(), keys.end());  // deterministic order

  const int64_t available = static_cast<int64_t>(keys.size());
  const int64_t limit = std::max<int64_t>(1, std::min<int64_t>(available, max_points));
  out.resize(3, limit);
  if (out_intensity != nullptr) out_intensity->resize(static_cast<size_t>(limit));
  for (int64_t k = 0; k < limit; ++k) {
    // Deterministic striding when the cell count exceeds the budget.
    const int64_t src = (limit == available)
                            ? k
                            : static_cast<int64_t>(static_cast<double>(k) * available / limit);
    const ThinEntry& e = cells[keys[static_cast<size_t>(src)]];
    out.col(k) = in.col(e.index);
    if (out_intensity != nullptr && in_intensity != nullptr &&
        e.index < static_cast<Eigen::Index>(in_intensity->size())) {
      (*out_intensity)[static_cast<size_t>(k)] = (*in_intensity)[static_cast<size_t>(e.index)];
    }
  }
  // Drop the cells that pointed at non-finite points (already filtered above).
}

bool hasValidIntensity(const std::vector<double>& values) {
  for (const double v : values) {
    if (std::isfinite(v) && v >= 0.0) return true;
  }
  return false;
}

}  // namespace

// ---------------------------------------------------------------------------
// Pipeline
// ---------------------------------------------------------------------------

PipelineResult align(const Matrix3X& target, const std::vector<double>* target_intensity,
                     const Matrix3X& source, const std::vector<double>* source_intensity,
                     const Isometry3d& initial_guess, const PipelineConfig& config) {
  const auto t_start = std::chrono::steady_clock::now();
  PipelineResult result;
  result.T = initial_guess;
  if (target.cols() == 0 || source.cols() == 0) return result;

  // ---------------------------------------------------------------- intensity
  bool use_intensity =
      config.use_intensity && target_intensity != nullptr && source_intensity != nullptr;
  std::vector<double> target_values;
  std::vector<double> source_values;
  if (use_intensity) {
    if (target_intensity->size() != static_cast<size_t>(target.cols()) ||
        source_intensity->size() != static_cast<size_t>(source.cols())) {
      use_intensity = false;
    } else {
      target_values = *target_intensity;
      source_values = *source_intensity;
      use_intensity = hasValidIntensity(target_values) && hasValidIntensity(source_values);
    }
  }
  if (use_intensity && config.normalize_intensity) {
    // Both channels are mapped to the [0, 255] convention the intensity weight
    // was calibrated for; this also removes a global gain/bias mismatch between
    // the two scans (different sensor, different calibration revision, ...).
    normalizeIntensityRobust(target_values);
    normalizeIntensityRobust(source_values);
  }
  result.intensity_used = use_intensity;

  // ------------------------------------------------------------------- levels
  const double scale = std::max(1.0, config.level_scale);
  int num_levels = std::max(1, config.num_levels);
  {
    // Do not build levels whose voxels are larger than the scene itself.
    double limit = config.coarsest_voxel_limit;
    if (!(limit > 0.0)) {
      const Vector3d extent = target.rowwise().maxCoeff() - target.rowwise().minCoeff();
      limit = config.coarsest_voxel_extent_ratio * extent.norm();
    }
    if (limit > 0.0) {
      while (num_levels > 1 &&
             config.voxel_size * std::pow(scale, num_levels - 1) > limit) {
        --num_levels;
      }
    }
  }
  const double pixel_ratio =
      (config.voxel_size > 1e-9) ? (config.pixel_size / config.voxel_size) : 0.1;

  struct Level {
    Level(double v, double p, double d, const VoxelMapConfig& cfg)
        : voxel(v), pixel(p), delta(d), map(cfg) {}
    double voxel = 0.5;
    double pixel = 0.05;
    double delta = 0.1;
    VoxelMap map;
    Matrix3X source;             ///< thinned source sample of this level
    std::vector<double> intensity;
  };

  std::vector<std::unique_ptr<Level>> levels(static_cast<size_t>(num_levels));
  for (int l = num_levels - 1; l >= 0; --l) {  // coarse -> fine
    const double voxel = config.voxel_size * std::pow(scale, l);
    const double pixel = std::max(1e-3, voxel * pixel_ratio);
    const double delta =
        config.loss_delta * std::pow(std::max(1e-6, voxel / std::max(1e-9, config.voxel_size)),
                                     config.loss_delta_scale);
    VoxelMapConfig map_config;
    map_config.voxel_size = voxel;
    map_config.pixel_size = pixel;
    map_config.min_points_per_voxel = config.min_points_per_voxel;
    map_config.use_planarity_check = config.use_planarity_check;
    map_config.planarity_threshold = config.planarity_threshold;
    map_config.min_inplane_ratio = config.min_inplane_ratio;
    map_config.smooth_radius = std::max(1, config.smooth_radius);
    map_config.use_intensity = use_intensity;

    levels[static_cast<size_t>(l)] = std::make_unique<Level>(voxel, pixel, delta, map_config);
    Level& level = *levels[static_cast<size_t>(l)];
    level.map.integrate(target, use_intensity ? &target_values : nullptr);
    gridThin(source, use_intensity ? &source_values : nullptr, voxel * config.source_leaf_scale,
             config.max_source_points, level.source,
             use_intensity ? &level.intensity : nullptr);
  }

  // ------------------------------------------------------------ solver config
  const auto make_solver_config = [&](const Level& level, int level_index, int max_iterations) {
    SolverConfig cfg;
    cfg.loss = config.loss;
    cfg.huber_delta = level.delta;
    cfg.huber_delta_intensity = level.delta;
    cfg.use_intensity = use_intensity && level_index <= config.intensity_max_level;
    cfg.intensity_weight = config.intensity_weight;
    cfg.intensity_max_range = config.intensity_max_range;
    cfg.max_iterations = max_iterations;
    cfg.max_correspondence_distance = config.max_correspondence_distance;
    cfg.use_degeneracy_projection = config.use_degeneracy_projection;
    cfg.degeneracy_eigen_ratio = config.degeneracy_eigen_ratio;
    cfg.weak_eigen_ratio = config.weak_degeneracy_ratio;
    cfg.max_source_points = config.max_source_points;
  cfg.plane_fallback_weight = config.plane_fallback_weight;
    // Validity is judged by the pipeline (see below), not by a single level.
    cfg.min_correspondence_ratio = 0.0;
    cfg.min_correspondence_count = 0;
    return cfg;
  };

  // ------------------------------------------------------------- hypotheses
  std::vector<Isometry3d> hypotheses;
  if (!config.search_initial_guess) {
    hypotheses.push_back(initial_guess);
  } else {
    const int yaw_steps = std::max(1, config.search_yaw_steps);
    const int trans_steps = std::max(1, config.search_translation_steps);
    const bool translate = config.search_translation > 0.0;
    const double yaw_range = config.search_yaw_deg * M_PI / 180.0;
    const auto sample = [](int steps, int i, double range) {
      if (steps <= 1) return 0.0;
      return -range + 2.0 * range * static_cast<double>(i) / static_cast<double>(steps - 1);
    };
    for (int yi = 0; yi < yaw_steps; ++yi) {
      const double yaw = sample(yaw_steps, yi, yaw_range);
      if (!translate) {
        Vector6d xi = Vector6d::Zero();
        xi(2) = yaw;
        hypotheses.push_back(initial_guess * expUpdate(xi));
        continue;
      }
      for (int xi_step = 0; xi_step < trans_steps; ++xi_step) {
        const double dx = sample(trans_steps, xi_step, config.search_translation);
        for (int yi_step = 0; yi_step < trans_steps; ++yi_step) {
          const double dy = sample(trans_steps, yi_step, config.search_translation);
          for (int zi_step = 0; zi_step < trans_steps; ++zi_step) {
            const double dz = sample(trans_steps, zi_step, config.search_translation);
            Vector6d xi = Vector6d::Zero();
            xi(2) = yaw;
            xi(3) = dx;
            xi(4) = dy;
            xi(5) = dz;
            hypotheses.push_back(initial_guess * expUpdate(xi));
          }
        }
      }
    }
  }
  result.num_hypotheses = static_cast<int>(hypotheses.size());
  std::vector<Isometry3d> hypothesis_poses = hypotheses;
  std::vector<double> hypothesis_costs(hypotheses.size(),
                                      std::numeric_limits<double>::infinity());

  const int coarse = num_levels - 1;
  const Level& coarse_level = *levels[static_cast<size_t>(coarse)];

  // Phase 1: score the hypotheses on the coarsest level with a subsample.
  if (hypotheses.size() > 1) {
    Matrix3X search_points;
    std::vector<double> search_intensity;
    {
      // A small, fixed subsample keeps the scoring cost per hypothesis low and
      // identical across hypotheses (so the costs are comparable).
      const double leaf = coarse_level.voxel * std::max(1.0, config.source_leaf_scale) * 2.0;
      gridThin(coarse_level.source, use_intensity ? &coarse_level.intensity : nullptr, leaf,
               config.max_search_points, search_points,
               use_intensity ? &search_intensity : nullptr);
    }
    for (size_t h = 0; h < hypotheses.size(); ++h) {
      Solver solver(coarse_level.map, search_points,
                    use_intensity ? &search_intensity : nullptr,
                    make_solver_config(coarse_level, coarse, config.search_iterations));
      Isometry3d T = hypotheses[h];
      solver.align(T);
      hypothesis_poses[h] = T;
      hypothesis_costs[h] = solver.result().final_cost;
    }
    result.hypothesis_costs = hypothesis_costs;
  } else {
    result.hypothesis_costs = hypothesis_costs;
  }

  // Pick the hypotheses that are refined through the whole pyramid.
  std::vector<size_t> order(hypotheses.size());
  for (size_t h = 0; h < order.size(); ++h) order[h] = h;
  if (hypotheses.size() > 1) {
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return hypothesis_costs[a] < hypothesis_costs[b];
    });
  }
  const size_t refine_count =
      static_cast<size_t>(std::max(1, std::min<int>(config.max_hypotheses,
                                                    static_cast<int>(order.size()))));

  // Phase 2: coarse-to-fine refinement of the selected hypotheses.
  double best_cost = std::numeric_limits<double>::infinity();
  Isometry3d best_pose = initial_guess;
  SolverResult best_solver_result;
  std::vector<LevelReport> best_reports;
  int best_hypothesis = 0;
  bool have_best = false;

  for (size_t rank = 0; rank < refine_count; ++rank) {
    const size_t h = order[rank];
    Isometry3d T = hypothesis_poses[h];
    std::vector<LevelReport> reports(static_cast<size_t>(num_levels));
    SolverResult last;
    for (int l = num_levels - 1; l >= 0; --l) {
      Level& level = *levels[static_cast<size_t>(l)];
      if (level.source.cols() == 0) continue;
      // Multi-scale correspondence cascade: this level plus the coarser ones.
      std::vector<const VoxelMap*> cascade;
      const int cascade_levels =
          (l == 0) ? 1 : std::max(1, config.correspondence_cascade);
      for (int c = l; c < num_levels && c < l + cascade_levels; ++c) {
        cascade.push_back(&levels[static_cast<size_t>(c)]->map);
      }
      // Photometric correspondences come from *coarser* patches when a
      // photometric scale offset is configured: a texture pattern (a 2.4 m
      // window grid, brick courses, foliage) is invisible inside a fine patch,
      // so the fine intensity image is flat and its Jacobian vanishes. The
      // coarse patch's height image is never used, only its intensity image and
      // its (u, v) frame, so the curvature bias of a coarse geometric patch does
      // not enter the estimate.
      std::vector<const VoxelMap*> intensity_maps;
      if (use_intensity && config.photometric_level_offset > 0) {
        for (int c = l + config.photometric_level_offset; c < num_levels; ++c) {
          intensity_maps.push_back(&levels[static_cast<size_t>(c)]->map);
        }
      }
      Solver solver(cascade, intensity_maps, level.source,
                    use_intensity ? &level.intensity : nullptr,
                    make_solver_config(level, l, config.max_iterations));
      solver.align(T);
      last = solver.result();
      LevelReport report;
      report.level = l;
      report.voxel_size = level.voxel;
      report.pixel_size = level.pixel;
      report.loss_delta = level.delta;
      report.map_voxels = static_cast<int>(level.map.numObservedVoxels());
      report.source_points = static_cast<int>(level.source.cols());
      report.iterations = last.iterations;
      report.converged = last.converged;
      report.valid = last.valid;
      report.initial_cost = last.initial_cost;
      report.final_cost = last.final_cost;
      report.correspondence_ratio = last.correspondence_ratio;
      report.effective_points = last.effective_points;
      reports[static_cast<size_t>(l)] = report;
    }
    if (!have_best || last.final_cost < best_cost) {
      have_best = true;
      best_cost = last.final_cost;
      best_pose = T;
      best_solver_result = last;
      best_reports = reports;
      best_hypothesis = static_cast<int>(h);
    }
  }

  // -------------------------------------------------------------- assemble
  result.T = best_pose;
  result.best_hypothesis = best_hypothesis;
  result.final_cost = best_cost;
  result.levels = best_reports;
  if (!best_reports.empty()) {
    result.initial_cost = best_reports[static_cast<size_t>(coarse)].initial_cost;
    // Refinement gain of the finest level (its entry cost is the cost the coarse
    // levels handed over).
    if (best_reports[0].initial_cost > 0.0) {
      result.cost_ratio = best_reports[0].final_cost / best_reports[0].initial_cost;
    }
  }
  int iterations = 0;
  for (const LevelReport& r : best_reports) iterations += r.iterations;
  result.iterations = iterations;
  result.converged = best_solver_result.converged;
  result.effective_points = best_solver_result.effective_points;
  result.total_points = best_solver_result.total_points;
  result.correspondence_ratio = best_solver_result.correspondence_ratio;
  result.condition_number = best_solver_result.condition_number;
  result.num_degenerate = best_solver_result.num_degenerate;
  result.degeneracy_eigenvalues = best_solver_result.degeneracy_eigenvalues;
  result.degeneracy_eigenvectors = best_solver_result.degeneracy_eigenvectors;
  result.num_weak = best_solver_result.num_weak;
  result.valid = result.converged &&
                 result.effective_points >= config.min_correspondence_count &&
                 result.correspondence_ratio >= config.min_correspondence_ratio;

  // ---------------------------------------------------------------- metrics
  if (config.compute_fitness_metrics && source.cols() > 0) {
    Matrix3X metric_target;
    if (target.cols() > config.max_metric_target_points) {
      gridThin(target, nullptr, config.voxel_size * 0.5, config.max_metric_target_points,
               metric_target, nullptr);
    } else {
      metric_target = target;
    }
    NearestNeighborIndex index;
    index.build(metric_target);
    double sum = 0.0;
    int64_t inliers = 0;
    int64_t counted = 0;
    for (Eigen::Index i = 0; i < source.cols(); ++i) {
      const Vector3d p = best_pose * source.col(i);
      if (!p.allFinite()) continue;
      double sq = 0.0;
      Eigen::Index idx = 0;
      if (!index.nearest(p, sq, idx)) continue;
      const double d = std::sqrt(sq);
      sum += d;
      if (d <= config.inlier_threshold) ++inliers;
      ++counted;
    }
    if (counted > 0) {
      result.fitness_score = sum / static_cast<double>(counted);
      result.inlier_ratio = static_cast<double>(inliers) / static_cast<double>(counted);
    }
  }

  result.elapsed_ms =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_start)
          .count();
  return result;
}

}  // namespace bievr
