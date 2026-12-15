// SPDX-License-Identifier: BSD-3-Clause
//
// Implementation of the BIEVR registration pipeline. See bievr_pipeline.h.

#include "pcl_bievr/bievr_pipeline.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <unordered_map>
#include <thread>

namespace bievr {
void PipelineConfig::expandPreset() {
  // Each value below is measured (docs/REVIEW.md 12) - the presets are named
  // points on the measured speed/accuracy frontier, not guesses.
  if (preset == PipelinePreset::kBalanced) {
    num_levels = 3;
    max_source_points = 20000;
    max_iterations = 12;
    polish_iterations = 8;
    max_hypotheses = 1;
    compute_fitness_metrics = false;
    smooth_radius = 1;
    target_thin_leaf = voxel_size * 0.4;
    polish_winner_only = true;  // measured: -15 % refinement, +/-0.5 mm per scene
  } else if (preset == PipelinePreset::kRealtime) {
    num_levels = 3;
    max_source_points = 6000;
    max_iterations = 8;
    polish_iterations = 5;
    polish_loss_delta = 0.02;
    search_iterations = 5;
    max_hypotheses = 1;
    compute_fitness_metrics = false;
    smooth_radius = 1;
    target_thin_leaf = voxel_size * 0.4;
    polish_winner_only = true;  // measured: -15 % refinement, +/-0.5 mm per scene
    // The k-NN plane and cylinder terms stay ON: dropping them to save ~25 ms
    // pushed the street facade scene 19.6 mm off (a valid-looking local minimum),
    // they are the difference between 2.6 mm and a wrong answer.
  }
  preset = PipelinePreset::kAccurate;  // expanded: align() must not re-apply
}

PipelineConfig PipelineConfig::makePreset(PipelinePreset which) {
  PipelineConfig config;
  config.preset = which;
  config.expandPreset();
  return config;
}

PipelineConfig PipelineConfig::makePureCoinBievr(PipelinePreset which) {
  PipelineConfig config = makePreset(which);
  // The three additions to COIN-BIEVR, all off (docs/REVIEW.md 27 and 28).
  config.use_cylinders = false;
  config.use_source_cylinders = false;
  config.use_point_planes = false;
  return config;
}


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
  // `max_points <= 0` means "no cap" (the same convention as
  // SolverConfig::max_source_points). A cap of 0 used to clamp to a single point,
  // which silently emptied every map built from this cloud.
  const int64_t limit = (max_points <= 0 || max_points > available) ? available : max_points;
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


using Clock = std::chrono::steady_clock;
Clock::time_point clockNow() { return Clock::now(); }
double msSince(const Clock::time_point& t) {
  return std::chrono::duration<double, std::milli>(Clock::now() - t).count();
}

/// One pyramid level of the *target* side: the fixed geometry of the level plus
/// its voxel map. Immutable once prepareMap() has returned - that is what makes
/// one prepared map shareable between frames and between threads.
struct PreparedLevel {
  PreparedLevel(double v, double p, double d, const VoxelMapConfig& cfg)
      : voxel(v), pixel(p), delta(d), map(cfg) {}
  double voxel = 0.5;
  double pixel = 0.05;
  double delta = 0.1;
  VoxelMap map;
};

/// The per-frame half of a level: the source sample thinned to this level's
/// leaf. Rebuilt for every source cloud; never shared between registrations.
struct FrameLevel {
  Matrix3X source;              ///< thinned source sample of this level
  std::vector<double> intensity;
};

std::uint64_t hashBytes(std::uint64_t h, const void* data, size_t size) {
  // FNV-1a over the raw bytes; only used to fingerprint inputs (never as a
  // decision variable of the estimator itself).
  const unsigned char* bytes = static_cast<const unsigned char*>(data);
  for (size_t i = 0; i < size; ++i) {
    h ^= static_cast<std::uint64_t>(bytes[i]);
    h *= 1099511628211ull;
  }
  return h;
}

/// Hashes one scalar (double/int/bool). Written field by field rather than over
/// the object representation: a struct's padding bytes are indeterminate, so a
/// byte-wise hash of a config could differ between two objects that hold exactly
/// the same settings.
void hashValue(std::uint64_t& h, double value) { h = hashBytes(h, &value, sizeof(double)); }
void hashValue(std::uint64_t& h, int value) { h = hashBytes(h, &value, sizeof(int)); }
void hashValue(std::uint64_t& h, int64_t value) { h = hashBytes(h, &value, sizeof(int64_t)); }
void hashValue(std::uint64_t& h, bool value) {
  const unsigned char byte = value ? 1u : 0u;
  h = hashBytes(h, &byte, 1u);
}
void hashValue(std::uint64_t& h, const CylinderConfig& c) {
  hashValue(h, c.slab_thickness);
  hashValue(h, c.cell_size);
  hashValue(h, c.max_footprint);
  hashValue(h, c.link_shift);
  hashValue(h, c.max_gap_slabs);
  hashValue(h, c.min_slab_points);
  hashValue(h, c.min_points);
  hashValue(h, c.min_radius);
  hashValue(h, c.max_radius);
  hashValue(h, c.min_length);
  hashValue(h, c.max_rms);
  hashValue(h, c.min_coverage_deg);
  hashValue(h, c.min_inlier_ratio);
  hashValue(h, c.max_tilt_deg);
  hashValue(h, c.duplicate_radius);
  hashValue(h, c.horizontal_pipes);
}
void hashValue(std::uint64_t& h, const PointPlaneConfig& c) {
  hashValue(h, c.thin_leaf);
  hashValue(h, c.k);
  hashValue(h, c.max_radius);
  hashValue(h, c.max_planarity);
  hashValue(h, c.max_thickness);
  hashValue(h, c.min_extent_ratio);
  hashValue(h, c.min_neighbors);
  hashValue(h, c.max_distance);
}

}  // namespace

// ---------------------------------------------------------------------------
// Pipeline
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// scan-to-map: build the target side once, register every source against it
// ---------------------------------------------------------------------------
struct PreparedMap::Impl {
  PipelineConfig config;            ///< expanded preset, the settings baked into the maps
  bool target_intensity_ok = false; ///< the maps carry an intensity channel
  int num_levels = 0;               ///< after the target-extent clamp
  std::vector<std::unique_ptr<PreparedLevel>> levels;
  std::vector<Cylinder> cylinders;
  PointPlaneIndex point_planes;
  Matrix3X metric_target;           ///< thinned copy the metric index points into
  NearestNeighborIndex metric_index;
  bool metric_index_ok = false;
  PipelineTiming timing;            ///< the one-off build cost
  std::uint64_t signature = 0;
};

PreparedMap::PreparedMap() : impl_(std::make_unique<Impl>()) {}
PreparedMap::~PreparedMap() = default;
PreparedMap::PreparedMap(PreparedMap&&) noexcept = default;
PreparedMap& PreparedMap::operator=(PreparedMap&&) noexcept = default;

bool PreparedMap::empty() const { return impl_ == nullptr || impl_->levels.empty(); }
const PipelineConfig& PreparedMap::config() const { return impl_->config; }
int PreparedMap::numLevels() const { return impl_->num_levels; }
int PreparedMap::numCylinders() const { return static_cast<int>(impl_->cylinders.size()); }
const PipelineTiming& PreparedMap::buildTiming() const { return impl_->timing; }
std::uint64_t PreparedMap::signature() const { return impl_->signature; }

std::uint64_t preparedMapSignature(const Matrix3X& target,
                                   const std::vector<double>* target_intensity,
                                   const PipelineConfig& config_in) {
  // Only settings that can change the maps themselves. The per-frame knobs
  // (solver weights, iteration counts, source sampling, validation gates) are
  // deliberately absent: a caller must be able to re-register with a different
  // iteration budget without rebuilding the map. Keep this list in sync when a
  // new map-affecting setting is added to PipelineConfig.
  PipelineConfig config = config_in;
  if (config.preset != PipelinePreset::kAccurate) config.expandPreset();
  std::uint64_t h = 1469598103934665603ull;  // FNV-1a 64 offset basis
  hashValue(h, config.voxel_size);
  hashValue(h, config.pixel_size);
  hashValue(h, config.level_scale);
  hashValue(h, config.num_levels);
  hashValue(h, config.min_points_per_voxel);
  hashValue(h, config.use_planarity_check);
  hashValue(h, config.planarity_threshold);
  hashValue(h, config.min_inplane_ratio);
  hashValue(h, config.smooth_radius);
  hashValue(h, config.weight_by_range);
  hashValue(h, config.target_thin_leaf);
  hashValue(h, config.loss_delta);
  hashValue(h, config.loss_delta_scale);
  hashValue(h, config.coarsest_voxel_limit);
  hashValue(h, config.coarsest_voxel_extent_ratio);
  hashValue(h, config.use_intensity);
  hashValue(h, config.normalize_intensity);
  hashValue(h, config.source_leaf_scale);
  hashValue(h, config.use_cylinders);
  hashValue(h, config.cylinder);
  hashValue(h, config.min_cylinder_points);
  hashValue(h, config.use_point_planes);
  hashValue(h, config.point_plane_weight > 0.0);
  hashValue(h, config.point_plane);
  hashValue(h, config.min_point_plane_points);
  hashValue(h, config.max_metric_target_points);
  hashValue(h, config.compute_fitness_metrics);
  hashValue(h, static_cast<int64_t>(target.cols()));
  if (target.cols() > 0) {
    h = hashBytes(h, target.data(), sizeof(double) * static_cast<size_t>(target.size()));
  }
  const bool intensity_ok = target_intensity != nullptr &&
                            target_intensity->size() == static_cast<size_t>(target.cols());
  hashValue(h, intensity_ok);
  if (intensity_ok && !target_intensity->empty()) {
    h = hashBytes(h, target_intensity->data(), sizeof(double) * target_intensity->size());
  }
  return h;
}

PreparedMap prepareMap(const Matrix3X& target, const std::vector<double>* target_intensity,
                       PipelineConfig config) {
  PreparedMap prepared;
  PreparedMap::Impl& impl = *prepared.impl_;
  if (config.preset != PipelinePreset::kAccurate) config.expandPreset();
  impl.config = config;
  impl.signature = preparedMapSignature(target, target_intensity, config);
  if (target.cols() == 0) return prepared;  // empty handle: registerToMap() returns the guess

  // ---------------------------------------------------------------- intensity
  // Target side only. Whether the photometric term is actually *used* is a
  // per-frame decision (registerToMap), because the source intensity can be
  // missing or invalid for one frame and valid for the next. The maps must not
  // depend on that: they are built with an intensity channel whenever the target
  // has one. Geometry does not read those channels (VoxelMap keeps the intensity
  // layer separate from the bump layer), so a frame without intensity is still
  // bit-identical to the old single-shot path.
  bool target_intensity_ok = config.use_intensity && target_intensity != nullptr;
  std::vector<double> target_values;
  if (target_intensity_ok) {
    if (target_intensity->size() != static_cast<size_t>(target.cols())) {
      target_intensity_ok = false;
    } else {
      target_values = *target_intensity;
      target_intensity_ok = hasValidIntensity(target_values);
      if (target_intensity_ok && config.normalize_intensity) {
        // Both channels are mapped to the [0, 255] convention the intensity
        // weight was calibrated for; this also removes a global gain/bias
        // mismatch between the two scans. The source channel is normalised in
        // registerToMap, with the same operator.
        normalizeIntensityRobust(target_values);
      }
    }
  }
  impl.target_intensity_ok = target_intensity_ok;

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

  impl.num_levels = num_levels;

  const auto map_build_start = clockNow();
  // The maps may be built from a thinner cloud than the one the caller passed
  // (PipelineConfig::target_thin_leaf); the cylinders, the k-NN plane index and
  // the metrics use the full cloud - they need detail the patches do not. All of
  // it is target-only, which is why it lives here and not in registerToMap().
  Matrix3X map_target = target;
  std::vector<double> map_target_values = target_values;
  if (config.target_thin_leaf > 0.0) {
    Matrix3X thinned;
    std::vector<double> thinned_values;
    gridThin(target, target_intensity_ok ? &target_values : nullptr, config.target_thin_leaf, 0, thinned,
             target_intensity_ok ? &thinned_values : nullptr);
    if (thinned.cols() > 0) {
      map_target = std::move(thinned);
      map_target_values = std::move(thinned_values);
    }
  }
  std::vector<std::unique_ptr<PreparedLevel>>& levels = impl.levels;
  levels.resize(static_cast<size_t>(num_levels));
  // The levels are independent: separate maps, built from the same target. They
  // are built concurrently, one level per worker (and each map integrator is then
  // left single-threaded, so the two cores are shared between levels instead of
  // oversubscribed within one map). Nothing here depends on the schedule: every
  // level is built from the same input with the same code, and the map build is
  // thread-count independent (tested) - which is what lets one prepared map be
  // reused across calls and across threads.
  const auto buildLevel = [&](int l) {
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
    map_config.weight_by_range = config.weight_by_range;
    map_config.use_intensity = target_intensity_ok;
    // A prepared map is built once and only queried afterwards (see
    // PreparedMap), so the incremental bookkeeping (LRU order, pending points)
    // is dead weight here.
    map_config.batch_only = true;
    map_config.max_threads = 1;  // the level loop itself is the parallelism here

    levels[static_cast<size_t>(l)] = std::make_unique<PreparedLevel>(voxel, pixel, delta, map_config);
    PreparedLevel& level = *levels[static_cast<size_t>(l)];
    if (l == 0) {
      level.map.integrate(map_target, target_intensity_ok ? &map_target_values : nullptr);
    } else {
      // Coarse levels need far fewer points per voxel to fit the same patch, so
      // the thinning leaf follows the voxel size: 0.1 / 0.2 / 0.4 m for
      // 0.25 / 0.5 / 1.0 m voxels. Thinning the already-thinned cloud keeps the
      // extra cost at a couple of milliseconds.
      Matrix3X level_target;
      std::vector<double> level_values;
      gridThin(map_target, target_intensity_ok ? &map_target_values : nullptr,
               config.target_thin_leaf * std::pow(scale, l), 0, level_target,
               target_intensity_ok ? &level_values : nullptr);
      level.map.integrate(level_target, target_intensity_ok ? &level_values : nullptr);
    }
    // Build the map's query accelerators here, inside the per-level worker: the
    // solver would otherwise build them lazily from several threads at once on
    // its first iteration (a race that made sparse scenes non-reproducible).
    level.map.buildQueryIndexes();
    // The prepared map is immutable from here on (see PreparedMap), so the raw
    // images the integrator accumulates into are dead weight: dropping them cuts
    // the per-voxel footprint by a third without touching a single value the
    // solver reads.
    level.map.releaseBuildImages();
  };
  // Cylinders and the per-point plane index are target-side jobs about the *cloud*
  // rather than the pyramid, so they are independent of the levels and of each
  // other. They used to run one after another once the level pool had finished,
  // which left a core idle for a third of the build; now all of them are jobs on
  // one worker set. Every job writes only its own object, so the schedule - and
  // the thread count - cannot change a value: the built map and every diagnostic
  // stay bit-identical (96-case fingerprint).
  std::vector<Cylinder>& cylinders = impl.cylinders;
  PointPlaneIndex& point_planes = impl.point_planes;
  const bool want_cylinders = config.use_cylinders &&
                              static_cast<int64_t>(target.cols()) >= config.min_cylinder_points;
  const bool want_point_planes = config.use_point_planes && config.point_plane_weight > 0.0 &&
                                 static_cast<int64_t>(target.cols()) >= config.min_point_plane_points;
  const bool want_metrics = config.compute_fitness_metrics && target.cols() > 0;
  const auto runJob = [&](int job) {
    if (job < num_levels) {
      buildLevel(job);
      return;
    }
    job -= num_levels;
    if (want_cylinders && job-- == 0) {
      const auto start = std::chrono::steady_clock::now();
      std::vector<Cylinder> extracted = extractCylinders(target, config.cylinder);
      cylinders = std::move(extracted);
      impl.timing.cylinders_ms = std::chrono::duration<double, std::milli>(
                                     std::chrono::steady_clock::now() - start).count();
      return;
    }
    if (want_point_planes && job-- == 0) {
      PointPlaneConfig pp = config.point_plane;
      const auto start = std::chrono::steady_clock::now();
      point_planes.build(target, pp);
      impl.timing.point_planes_ms = std::chrono::duration<double, std::milli>(
                                        std::chrono::steady_clock::now() - start).count();
      return;
    }
    if (want_metrics) {
      const auto metric_start = clockNow();
      if (target.cols() > config.max_metric_target_points) {
        gridThin(target, nullptr, config.voxel_size * 0.5, config.max_metric_target_points,
                 impl.metric_target, nullptr);
      } else {
        impl.metric_target = target;
      }
      impl.metric_index.build(impl.metric_target);
      impl.metric_index_ok = true;
      impl.timing.metrics_ms = msSince(metric_start);
    }
  };
  const int num_jobs = num_levels + (want_cylinders ? 1 : 0) + (want_point_planes ? 1 : 0) +
                       (want_metrics ? 1 : 0);
  {
    int workers = (config.max_threads > 0) ? config.max_threads
                                           : static_cast<int>(std::thread::hardware_concurrency());
    if (workers <= 0) workers = 1;
    workers = std::min(workers, num_jobs);
    if (workers <= 1) {
      // Coarsest first, as before, so a serial build visits the levels in the same
      // order it used to.
      for (int j = num_levels - 1; j >= 0; --j) runJob(j);
      for (int j = num_levels; j < num_jobs; ++j) runJob(j);
    } else {
      std::atomic<int> next_job{0};
      std::vector<std::thread> pool;
      pool.reserve(static_cast<size_t>(workers));
      for (int t = 0; t < workers; ++t) {
        pool.emplace_back([&]() {
          while (true) {
            const int j = next_job.fetch_add(1);
            if (j >= num_jobs) break;
            runJob(j);
          }
        });
      }
      for (std::thread& thread : pool) thread.join();
    }
  }

  // The pool above is the whole target-side build now, so this is its wall clock;
  // cylinders_ms / point_planes_ms / metrics_ms are the durations of the jobs
  // inside it (they overlap, so they do not sum to it - see PipelineTiming).
  impl.timing.map_build_ms = msSince(map_build_start);


  return prepared;
}

PipelineResult registerToMap(const PreparedMap& prepared, const Matrix3X& source,
                             const std::vector<double>* source_intensity,
                             const Isometry3d& initial_guess, PipelineConfig config) {
  const auto t_start = clockNow();
  PipelineResult result;
  result.T = initial_guess;
  const PreparedMap::Impl& prep = *prepared.impl_;
  if (prep.num_levels <= 0 || prep.levels.empty() || source.cols() == 0) return result;
  if (config.preset != PipelinePreset::kAccurate) config.expandPreset();

  // The maps are already built, so the *handle* owns every map-side setting: a
  // caller cannot mix a 0.25 m pyramid with 0.5 m solver gates. Per-frame
  // settings (weights, iterations, source sampling, validation) come from
  // `config`. When both are the same (what align() does) this is bit-identical
  // to the single-shot path.
  const PipelineConfig& map_config = prep.config;
  const int num_levels = prep.num_levels;
  const std::vector<Cylinder>& cylinders = prep.cylinders;
  const PointPlaneIndex& point_planes = prep.point_planes;
  const double cylinder_ms = prep.timing.cylinders_ms;
  const double point_plane_ms = prep.timing.point_planes_ms;

  PipelineTiming timing;

  // ---------------------------------------------------------------- intensity
  bool use_intensity = config.use_intensity && prep.target_intensity_ok &&
                       source_intensity != nullptr;
  std::vector<double> source_values;
  if (use_intensity) {
    if (source_intensity->size() != static_cast<size_t>(source.cols())) {
      // A stale/one-off intensity vector must not silently mix with this cloud.
      use_intensity = false;
    } else {
      source_values = *source_intensity;
      use_intensity = hasValidIntensity(source_values);
      if (use_intensity && config.normalize_intensity) normalizeIntensityRobust(source_values);
    }
  }
  result.intensity_used = use_intensity;

  // -------------------------------------------------------------- source side
  // This is the only part of the pyramid that depends on the source cloud: the
  // per-level sample, thinned to the leaf the prepared level asks for. It is
  // reported under map_build_ms so that align()'s stage breakdown adds up to the
  // same numbers as before the split.
  const auto sample_start = clockNow();
  std::vector<FrameLevel> frames(static_cast<size_t>(num_levels));
  // The levels are independent and gridThin() keeps every bit of state local, so
  // they are sampled side by side: each level's sample is exactly the one the
  // serial loop produced (same leaf, same cap, same deterministic ordering), which
  // keeps the per-frame source pyramid bit-identical. This is the only per-frame
  // stage with real parallel headroom left - the source cylinders are a RANSAC
  // sequence whose draw order is part of the result.
  const auto thin_level = [&](int l) {
    const PreparedLevel& level = *prep.levels[static_cast<size_t>(l)];
    FrameLevel& frame = frames[static_cast<size_t>(l)];
    gridThin(source, use_intensity ? &source_values : nullptr,
             level.voxel * map_config.source_leaf_scale, config.max_source_points, frame.source,
             use_intensity ? &frame.intensity : nullptr);
  };
  int thin_threads = (config.max_threads > 0) ? config.max_threads
                                             : static_cast<int>(std::thread::hardware_concurrency());
  if (thin_threads <= 0) thin_threads = 1;
  thin_threads = std::min(thin_threads, num_levels);
  if (thin_threads <= 1) {
    for (int l = num_levels - 1; l >= 0; --l) thin_level(l);
  } else {
    std::atomic<int> next_level{0};
    const auto worker = [&]() {
      while (true) {
        const int l = next_level.fetch_add(1);
        if (l >= num_levels) break;
        thin_level(l);
      }
    };
    std::vector<std::thread> helpers;
    helpers.reserve(static_cast<size_t>(thin_threads - 1));
    for (int t = 1; t < thin_threads; ++t) helpers.emplace_back(worker);
    worker();
    for (std::thread& helper : helpers) helper.join();
  }
  timing.map_build_ms = msSince(sample_start);

  // ----------------------------------------------------- source-side cylinders
  // Extracted from the *full* source cloud (a 0.125 m thinned level has too few
  // points for a circle fit), so every level shares one set of models. Source
  // models are per frame by nature; the target models come from the handle.
  std::vector<Cylinder> source_cylinders;
  double source_cylinder_ms = 0.0;
  if (config.use_source_cylinders && config.use_cylinders && !cylinders.empty() &&
      static_cast<int64_t>(source.cols()) >= config.min_cylinder_points) {
    const auto start = clockNow();
    source_cylinders = extractCylinders(source, config.cylinder);
    source_cylinder_ms = msSince(start);
  }
  const std::vector<Cylinder>* source_cylinder_ptr =
      source_cylinders.empty() ? nullptr : &source_cylinders;
  // `use_cylinders` is a *frame-side* switch as well as a map-side one: a handle
  // may carry the models (the extraction is part of the map and of its
  // signature), but this frame only hands them to its solvers when the config
  // says so. Without this line a per-frame `use_cylinders = false` was silently
  // ignored on any map that had been built with the models, which made the
  // cylinder model impossible to A/B on one map - and impossible to switch off
  // for a frame that does not want it (docs/REVIEW.md 27).
  const std::vector<Cylinder>* cylinder_ptr =
      (!config.use_cylinders || cylinders.empty()) ? nullptr : &cylinders;
  const PointPlaneIndex* point_plane_ptr = point_planes.empty() ? nullptr : &point_planes;
  int cylinder_matches = 0;
  {
    // A match count for diagnostics only, at the caller's initial guess.
    if (source_cylinder_ptr != nullptr && cylinder_ptr != nullptr) {
      const SourceCylinderBinding probe = bindSourceCylinders(
          Matrix3X(source.leftCols(0)), source_cylinders, cylinders, initial_guess,
          config.cylinder_binding);
      for (const int target_index : probe.target_of_cylinder) {
        if (target_index >= 0) ++cylinder_matches;
      }
    }
  }
  timing.source_cylinders_ms = source_cylinder_ms;

  // Every Solver that sees source points must get *all* the shared models. The
  // polish stage used to be constructed without them, which silently dropped the
  // cylinder/plane terms from the last (and most accurate) solve of every
  // alignment - a defect that only a diagnostic counter made visible. Attaching
  // through one helper keeps the three construction sites (pyramid, polish,
  // polish guard) in sync.
  const auto attach_terms = [&](Solver& solver) {
    solver.setCylinders(cylinder_ptr);
    solver.setPointPlanes(point_plane_ptr);
  };

  // ------------------------------------------------------------ solver config
  const auto make_solver_config = [&](const PreparedLevel& level, int level_index, int max_iterations) {
    SolverConfig cfg;
    cfg.max_threads = config.max_threads;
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
    cfg.prior_translation_weight = config.prior_translation_weight;
    cfg.prior_rotation_weight = config.prior_rotation_weight;
  cfg.plane_fallback_weight = config.plane_fallback_weight;
    cfg.line_weight = config.line_weight;
    cfg.blob_weight = config.blob_weight;
    cfg.line_perp_weight = config.line_perp_weight;
    cfg.structure_gate_fraction = config.structure_gate_fraction;
    cfg.count_correspondences = config.count_correspondences;
    // The unstructured (point-to-line) fallback is only meaningful on the finest
    // map: a 1-2 m voxel in an open field is a sliver, not a line.
    cfg.structure_max_voxel = level.voxel * 1.01;
    cfg.cylinder_weight = config.cylinder_weight;
    cfg.cylinder_gate = config.cylinder_gate;
    cfg.cylinder_first = config.cylinder_first;
    cfg.cylinder_relative = config.use_source_cylinders;
    // The plane term is gated on the *map's* finest voxel, not on whatever the
    // per-frame config happens to say: the maps are already built.
    const double pp_max_voxel = config.point_plane_max_voxel > 0.0
                                    ? config.point_plane_max_voxel
                                    : map_config.voxel_size * 1.01;
    // `use_point_planes` is a per-frame switch as well: the index is built with
    // the map, but this frame only uses it when the config says so (same rule as
    // `use_cylinders`, see docs/REVIEW.md 27).
    cfg.point_plane_weight =
        (config.use_point_planes && level.voxel <= pp_max_voxel) ? config.point_plane_weight : 0.0;
    cfg.point_plane_prefer = config.point_plane_prefer;
    // Validity is judged by the pipeline (see below), not by a single level.
    cfg.min_correspondence_ratio = 0.0;
    cfg.min_correspondence_count = 0;
    return cfg;
  };

  // ------------------------------------------------------------- hypotheses
  // A candidate is refined through the whole pyramid; the *selection* between
  // candidates is done on the finest level's robust cost (that is the quantity we
  // actually care about), while the *pruning* of a large sweep is done on a
  // medium level - scoring on the coarsest level alone cannot tell a yaw error
  // from a good pose once the ground patch is larger than the rotation lever arm
  // (measured: a parked-car park is flat in yaw at 2 m voxels but not at 1 m).
  struct Refined {
    Isometry3d pose = Isometry3d::Identity();
    SolverResult last;
    std::vector<LevelReport> reports;
  };

  const int coarse = num_levels - 1;
  const int score_level =
      std::min(std::max(0, config.search_score_level < 0 ? 1 : config.search_score_level), coarse);

  // The tight polish: one more solve on the finest level with a tighter robust
  // threshold, applied to the *winning* hypothesis only (docs/REVIEW.md 15).
  //
  // The pyramid's own cost - the same threshold for every hypothesis - is what
  // ranks candidates, so the polish no longer has to run on candidates that lose:
  // three refinements used to pay for three polishes, and two of them were thrown
  // away. The reported pose, cost and level-0 report are still those of the
  // polished solve, because the polish runs before the result is assembled.
  const auto polishInPlace = [&](Isometry3d& T, Refined& out, bool inside_refine) {
    if (config.polish_loss_delta <= 0.0 || num_levels <= 0) return;
    const auto polish_start = clockNow();
    const PreparedLevel& fine = *prep.levels[0];
    const FrameLevel& fine_frame = frames[0];
    if (fine_frame.source.cols() == 0 || !out.last.valid) return;
    // The pyramid's basin is already established, so a 5-10x tighter delta can
    // only move the pose *inside* the correct minimum - which is where the last
    // 1-2 mm live. Candidate ranking happens before this, on the pyramid's own
    // threshold for every hypothesis, so the comparison never mixes thresholds.

    SolverConfig polish_cfg = make_solver_config(fine, 0, config.polish_iterations);
    polish_cfg.huber_delta = config.polish_loss_delta;
    polish_cfg.huber_delta_intensity = config.polish_loss_delta;
    std::vector<const VoxelMap*> cascade{&fine.map};
    Solver polish(cascade, std::vector<const VoxelMap*>(), fine_frame.source,
                  use_intensity ? &fine_frame.intensity : nullptr, polish_cfg);
    attach_terms(polish);
    // The biased cylinder residual is kept out of the tight polish (see
    // PipelineConfig::cylinder_in_polish); the k-NN plane belongs there.
    if (!config.cylinder_in_polish) polish.setCylinders(nullptr);
    SourceCylinderBinding polish_binding;
    if (source_cylinder_ptr != nullptr && !cylinders.empty()) {
      polish_binding = bindSourceCylinders(fine_frame.source, source_cylinders, cylinders, T,
                                           config.cylinder_binding);
    }
    polish.setSourceCylinders(source_cylinder_ptr,
                              source_cylinder_ptr != nullptr ? &polish_binding : nullptr);
    const Isometry3d T_before = T;
    const LevelReport before = out.reports[0];
    const SolverResult base_result = out.last;
    polish.align(T);
    const SolverResult polished = polish.result();
    bool accept = polished.valid;
    double reported_cost = polished.final_cost;
    if (config.polish_guard) {
      Solver baseline(cascade, std::vector<const VoxelMap*>(), fine_frame.source,
                      use_intensity ? &fine_frame.intensity : nullptr,
                      make_solver_config(fine, 0, 1));
      attach_terms(baseline);
      const double cost_before = baseline.evaluateCost(T_before);
      const double cost_after = baseline.evaluateCost(T);
      accept = accept && (cost_after <= cost_before + 1e-9);
      reported_cost = accept ? cost_after : cost_before;
    }
    if (accept) {
      out.last = polished;
      out.last.final_cost = reported_cost;
      // Diagnostics follow the *number of points the model reached*, so keep
      // the pyramid's counts when the polish runs without that term.
      out.last.point_plane_points =
          std::max(polished.point_plane_points, base_result.point_plane_points);
      out.last.relative_cylinder_points =
          std::max(polished.relative_cylinder_points, base_result.relative_cylinder_points);
      LevelReport report = before;
      report.loss_delta = config.polish_loss_delta;
      report.iterations = before.iterations + polished.iterations;
      report.converged = polished.converged;
      report.valid = polished.valid;
      report.initial_cost = polished.initial_cost;
      report.final_cost = reported_cost;
      report.correspondence_ratio = polished.correspondence_ratio;
      report.effective_points = polished.effective_points;
      report.pose_stable = polished.pose_stable;
      report.counts = polished.counts;
      out.reports[0] = report;
    } else {
      T = T_before;
      out.last = base_result;
      out.last.final_cost = reported_cost;
      out.reports[0].final_cost = reported_cost;
    }
    // The stages are disjoint (see PipelineTiming): the polish pass is booked in
    // polish_ms only, and when it runs inside a refinement the refinement's own
    // total - which includes it - gives it back here, so refine_ms is the pyramid
    // work alone.
    const double polish_ms = msSince(polish_start);
    timing.polish_ms += polish_ms;
    if (inside_refine) timing.refine_ms -= polish_ms;
  };

  const auto refine = [&](const Isometry3d& start, bool do_polish) {
    const auto refine_start = clockNow();
    Refined out;
    Isometry3d T = start;
    out.reports.resize(static_cast<size_t>(num_levels));
    for (int l = num_levels - 1; l >= 0; --l) {
      const PreparedLevel& level = *prep.levels[static_cast<size_t>(l)];
      const FrameLevel& frame = frames[static_cast<size_t>(l)];
      if (frame.source.cols() == 0) continue;
      // Multi-scale correspondence cascade: this level plus the coarser ones.
      std::vector<const VoxelMap*> cascade;
      const int cascade_levels = (l == 0) ? 1 : std::max(1, config.correspondence_cascade);
      for (int c = l; c < num_levels && c < l + cascade_levels; ++c) {
        cascade.push_back(&prep.levels[static_cast<size_t>(c)]->map);
      }
      // Photometric correspondences from coarser patches (see
      // photometric_level_offset); the geometric residual always uses this level.
      std::vector<const VoxelMap*> intensity_maps;
      if (use_intensity && config.photometric_level_offset > 0) {
        for (int c = l + config.photometric_level_offset; c < num_levels; ++c) {
          intensity_maps.push_back(&prep.levels[static_cast<size_t>(c)]->map);
        }
      }
      Solver solver(cascade, intensity_maps, frame.source,
                    use_intensity ? &frame.intensity : nullptr,
                    make_solver_config(level, l, config.max_iterations));
      attach_terms(solver);
      // 3D-3D cylinder association for *this* level's source points, from the
      // pose the level starts at (the association is stable over a level: the
      // pose moves by far less than the 0.4 m line gate).
      SourceCylinderBinding binding;
      if (source_cylinder_ptr != nullptr && !cylinders.empty()) {
        binding = bindSourceCylinders(frame.source, source_cylinders, cylinders, T,
                                      config.cylinder_binding);
      }
      solver.setSourceCylinders(source_cylinder_ptr, source_cylinder_ptr != nullptr ? &binding : nullptr);
      const auto solve_start = clockNow();
      solver.align(T);
      if (timing.level_ms.size() < static_cast<size_t>(num_levels)) {
        timing.level_ms.assign(static_cast<size_t>(num_levels), 0.0);
      }
      timing.level_ms[static_cast<size_t>(l)] += msSince(solve_start);
      out.last = solver.result();
      LevelReport report;
      report.level = l;
      report.voxel_size = level.voxel;
      report.pixel_size = level.pixel;
      report.loss_delta = level.delta;
      report.map_voxels = static_cast<int>(level.map.numObservedVoxels());
      report.source_points = static_cast<int>(frame.source.cols());
      report.iterations = out.last.iterations;
      report.converged = out.last.converged;
      report.valid = out.last.valid;
      report.initial_cost = out.last.initial_cost;
      report.final_cost = out.last.final_cost;
      report.correspondence_ratio = out.last.correspondence_ratio;
      report.effective_points = out.last.effective_points;
      report.pose_stable = out.last.pose_stable;
      report.counts = out.last.counts;
      out.reports[static_cast<size_t>(l)] = report;
    }
    // The tight polish works on the pyramid's pose and on `out` (last result and
    // level-0 report) in place; the pose is published afterwards, exactly as when
    // this block lived inline here.
    if (do_polish) polishInPlace(T, out, /*inside_refine=*/true);
    out.pose = T;
    timing.refine_ms += msSince(refine_start);
    return out;
  };

  // Which of two refined candidates wins: a usable solve first, then the lower
  // finest-level cost.
  const auto better = [](const Refined& a, const Refined& b) {
    if (a.last.valid != b.last.valid) return a.last.valid;
    return a.last.final_cost < b.last.final_cost;
  };

  // Phase 0: the direct solve from the caller's initial guess.
  // When `polish_winner_only` is off (the default) every refinement carries its
  // own tight polish, exactly as before; when it is on, candidates are ranked on
  // the pyramid cost and only the winner is polished.
  const bool polish_in_refine = !config.polish_winner_only;
  Refined best = refine(initial_guess, polish_in_refine);
  timing.num_refinements = 1;
  int used_hypotheses = 1;
  int best_hypothesis = 0;
  std::vector<double> hypothesis_costs(1, best.last.final_cost);

  // Phase 1: a yaw sweep scored on `search_score_level`. Scoring is cheap (one
  // solve per candidate on that level), so it always runs; the expensive full
  // refinements only run when the sweep finds a candidate that scores better
  // than the direct solve did on the same level. That test is what catches a
  // confident-but-wrong local minimum (a pure yaw error over a ground-dominated
  // scene converges to a valid pose 5-20 deg off), which no validity flag or
  // weak-direction count can see.
  const bool want_search = config.search_initial_guess && config.search_yaw_deg > 0.0 &&
                           config.search_yaw_steps > 1;
  if (want_search) {
    const int yaw_steps = std::max(2, config.search_yaw_steps);
    const int trans_steps = std::max(1, config.search_translation_steps);
    const bool translate = config.search_translation > 0.0;
    const double yaw_range = config.search_yaw_deg * M_PI / 180.0;
    const auto sample = [](int steps, int i, double range) {
      if (steps <= 1) return 0.0;
      return -range + 2.0 * range * static_cast<double>(i) / static_cast<double>(steps - 1);
    };

    std::vector<Isometry3d> candidates;
    std::vector<double> candidate_costs;
    const PreparedLevel& score = *prep.levels[static_cast<size_t>(score_level)];
    const FrameLevel& score_frame = frames[static_cast<size_t>(score_level)];
    Matrix3X score_points;
    std::vector<double> score_intensity;
    gridThin(score_frame.source, use_intensity ? &score_frame.intensity : nullptr,
             score.voxel * std::max(1.0, config.source_leaf_scale) * 2.0, config.max_search_points,
             score_points, use_intensity ? &score_intensity : nullptr);

    const auto scoring_start = clockNow();
    for (int yi = 0; yi < yaw_steps; ++yi) {
      const double yaw = sample(yaw_steps, yi, yaw_range);
      for (int ti = 0; ti < trans_steps; ++ti) {
        Vector6d xi = Vector6d::Zero();
        xi(2) = yaw;
        if (translate) xi(3) = sample(trans_steps, ti, config.search_translation);
        if (std::abs(yaw) < 1e-9 && (!translate || std::abs(xi(3)) < 1e-9)) continue;  // = direct
        Isometry3d T = initial_guess * expUpdate(xi);
        Solver solver(score.map, score_points, use_intensity ? &score_intensity : nullptr,
                      make_solver_config(score, score_level, config.search_iterations));
        solver.setCylinders(cylinder_ptr);
        solver.align(T);
        candidates.push_back(T);
        candidate_costs.push_back(solver.result().final_cost);
      }
    }
    timing.sweep_ms += msSince(scoring_start);

    std::vector<size_t> order(candidates.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = k;
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return candidate_costs[a] < candidate_costs[b]; });

    const double direct_score =
        (static_cast<size_t>(score_level) < best.reports.size())
            ? best.reports[static_cast<size_t>(score_level)].final_cost
            : std::numeric_limits<double>::infinity();
    const bool sweep_is_promising =
        !order.empty() && candidate_costs[order[0]] < config.search_improvement_margin * direct_score;
    if (!config.search_on_demand || sweep_is_promising) {
      const size_t refine_count = std::min<size_t>(
          order.size(), static_cast<size_t>(std::max(1, config.max_hypotheses)));
      for (size_t rank = 0; rank < refine_count; ++rank) {
        const size_t k = order[rank];
        const auto candidate_start = clockNow();
        const double polish_before_candidate = timing.polish_ms;
        Refined candidate = refine(candidates[k], polish_in_refine);
        const double candidate_ms = msSince(candidate_start);
        const double polish_inside = timing.polish_ms - polish_before_candidate;
        // `refine` is the same lambda the direct solve uses and books its own
        // duration in refine_ms, so a candidate refinement used to land in *both*
        // refine_ms and sweep_ms - on park/1 realtime that made the reported stages
        // add up to ~1.6x the frame. Move the pass instead of counting it twice:
        // refine_ms is now the direct solve only, sweep_ms is scoring + candidates.
        // A candidate's own polish already subtracted itself from refine_ms inside
        // refine(); subtracting it again here is what once drove refine_ms negative
        // (round 27 exposed it: -54.5 ms on a park frame with two candidates).
        timing.sweep_ms += candidate_ms - polish_inside;
        timing.refine_ms -= (candidate_ms - polish_inside);
        hypothesis_costs.push_back(candidate_costs[k]);
        ++used_hypotheses;
        ++timing.num_refinements;
        // A sweep candidate has to beat the direct solve by a margin: on a
        // well-conditioned scene the two land in the same basin and picking the
        // marginally cheaper cost would only add noise to an already good pose.
        if (better(candidate, best) &&
            candidate.last.final_cost < config.search_accept_margin * best.last.final_cost) {
          best = candidate;
          best_hypothesis = static_cast<int>(hypothesis_costs.size()) - 1;
        }
      }
    }
  }

  // The winning hypothesis is polished once, at the tight threshold (only in
  // `polish_winner_only` mode - otherwise each refinement already did it).
  if (config.polish_winner_only) polishInPlace(best.pose, best, /*inside_refine=*/false);

  // ------------------------------------------------------------- assemble
  const Isometry3d& best_pose = best.pose;
  const SolverResult& best_solver_result = best.last;
  const std::vector<LevelReport>& best_reports = best.reports;
  const double best_cost = best.last.final_cost;
  result.hypothesis_costs = hypothesis_costs;
  // The models *this frame used*; 0 when the frame ran without them, even if the
  // handle carries them (see the note at `cylinder_ptr`).
  result.num_cylinders = static_cast<int>(cylinder_ptr != nullptr ? cylinders.size() : 0u);
  result.cylinder_ms = cylinder_ms;
  result.num_source_cylinders = static_cast<int>(source_cylinders.size());
  result.cylinder_matches = cylinder_matches;
  result.source_cylinder_ms = source_cylinder_ms;
  result.relative_cylinder_points = best_solver_result.relative_cylinder_points;
  result.num_point_planes = point_planes.numPlanesValid();
  result.point_plane_ms = point_plane_ms;
  result.point_plane_points = best_solver_result.point_plane_points;
  result.counts = best_solver_result.counts;
  if (!best_reports.empty()) result.counts = best_reports.front().counts;
  if (cylinder_ptr != nullptr) {
    // How many of the finest level's source points land on a cylinder surface.
    // Gated on the models *this frame used*, not on what the handle carries: a
    // frame that switched the term off must not report cylinder points.
    const FrameLevel& fine_level = frames[0];
    const Matrix3X moved =
        (best.pose.linear() * fine_level.source).colwise() + best.pose.translation();
    int on_cylinder = 0;
    for (Eigen::Index i = 0; i < moved.cols(); ++i) {
      for (const Cylinder& cylinder : cylinders) {
        const double t = cylinder.axial(moved.col(i));
        if (t < cylinder.t_min - 0.2 || t > cylinder.t_max + 0.2) continue;
        if (std::abs(cylinder.radial(moved.col(i)) - cylinder.radius) <= config.cylinder_gate) {
          ++on_cylinder;
          break;
        }
      }
    }
    result.cylinder_points = on_cylinder;
  }
  result.num_hypotheses = used_hypotheses;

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
  // The gate keeps its strict form. Accepting a plateaud pose as "converged" was
  // measured to be a bad trade: on the round-22 matrix it lifts valid from 14/28
  // to 23/28, but three grossly wrong solves (yaw 90 deg = 1.57 m, yaw 30 deg +
  // 2 m = 2.16 m, degenerate field = 73 mm) plateaud too and became valid, i.e.
  // it trades a cosmetic false reject for a dangerous false accept. A plateau
  // says the optimizer finished, not that it finished at the right place; that
  // distinction is published as PipelineResult::pose_stable instead.
  result.valid = result.converged &&
                 result.effective_points >= config.min_correspondence_count &&
                 result.correspondence_ratio >= config.min_correspondence_ratio;
  result.pose_stable = best_reports[0].pose_stable;

  // ---------------------------------------------------------------- metrics
  const auto metrics_start = clockNow();
  if (config.compute_fitness_metrics && source.cols() > 0 && prep.metric_index_ok) {
    // The tree over the (thinned) target lives in the prepared map: it is
    // target-only work, and it used to be rebuilt for every source cloud.
    const NearestNeighborIndex& index = prep.metric_index;
    // The metric queries the k-NN index once per source point - 87 k tree walks
    // on a single-scan pair - so the loop is cut into a fixed number of chunks
    // (each with its own partial sums, merged in chunk order) and spread over the
    // threads. Sampling order and summation order are unchanged, so the reported
    // numbers stay bit-identical: 46 -> 31 ms on the park scene.
    constexpr int kMetricChunks = 16;
    const Eigen::Index total = source.cols();
    const int chunks = (total >= kMetricChunks * 64) ? kMetricChunks : 1;
    struct Partial {
      double sum = 0.0;
      int64_t inliers = 0;
      int64_t counted = 0;
    };
    std::vector<Partial> partials(static_cast<size_t>(chunks));
    const auto runChunk = [&](int c) {
      const Eigen::Index begin = total * c / chunks;
      const Eigen::Index end = total * (c + 1) / chunks;
      Partial& out = partials[static_cast<size_t>(c)];
      for (Eigen::Index i = begin; i < end; ++i) {
        const Vector3d p = best_pose * source.col(i);
        if (!p.allFinite()) continue;
        double sq = 0.0;
        Eigen::Index idx = 0;
        if (!index.nearest(p, sq, idx)) continue;
        const double d = std::sqrt(sq);
        out.sum += d;
        if (d <= config.inlier_threshold) ++out.inliers;
        ++out.counted;
      }
    };
    int metric_threads = (config.max_threads > 0)
                             ? config.max_threads
                             : static_cast<int>(std::thread::hardware_concurrency());
    metric_threads = std::min(std::max(1, metric_threads), chunks);
    if (metric_threads <= 1) {
      for (int c = 0; c < chunks; ++c) runChunk(c);
    } else {
      std::vector<std::thread> pool;
      pool.reserve(static_cast<size_t>(metric_threads));
      std::atomic<int> next_chunk{0};
      for (int t = 0; t < metric_threads; ++t) {
        pool.emplace_back([&]() {
          while (true) {
            const int c = next_chunk.fetch_add(1);
            if (c >= chunks) break;
            runChunk(c);
          }
        });
      }
      for (std::thread& thread : pool) thread.join();
    }
    double sum = 0.0;
    int64_t inliers = 0;
    int64_t counted = 0;
    for (const Partial& p : partials) {
      sum += p.sum;
      inliers += p.inliers;
      counted += p.counted;
    }
    if (counted > 0) {
      result.fitness_score = sum / static_cast<double>(counted);
      result.inlier_ratio = static_cast<double>(inliers) / static_cast<double>(counted);
    }
  }

  timing.metrics_ms = msSince(metrics_start);
  result.timing = timing;
  result.elapsed_ms =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_start)
          .count();
  return result;
}


PipelineResult align(const Matrix3X& target, const std::vector<double>* target_intensity,
                     const Matrix3X& source, const std::vector<double>* source_intensity,
                     const Isometry3d& initial_guess, PipelineConfig config) {
  const auto t_start = clockNow();
  PipelineResult result;
  result.T = initial_guess;
  if (target.cols() == 0 || source.cols() == 0) return result;
  // One shot = the two halves of scan-to-map with nothing in between. Keeping
  // the single-shot entry point expressed *through* the reuse path is what makes
  // the two bit-identical by construction instead of by careful duplication.
  const PreparedMap prepared = prepareMap(target, target_intensity, config);
  result = registerToMap(prepared, source, source_intensity, initial_guess, config);
  const PipelineTiming& build = prepared.buildTiming();
  result.timing.map_build_ms += build.map_build_ms;
  // Informational: the map-side jobs are individually timed, and they are already
  // part of map_build_ms (they run in the same worker pool), so only the
  // per-frame metrics are added to metrics_ms here.
  result.timing.cylinders_ms += build.cylinders_ms;
  result.timing.point_planes_ms += build.point_planes_ms;
  result.cylinder_ms = build.cylinders_ms;
  result.point_plane_ms = build.point_planes_ms;
  result.elapsed_ms = msSince(t_start);
  return result;
}

}  // namespace bievr
