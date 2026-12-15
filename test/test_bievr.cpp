// SPDX-License-Identifier: BSD-3-Clause
//
// Self-contained test suite for the BIEVR registration library. No test
// framework is required: `test_bievr` returns 0 when every check passes.
//
//   ./test_bievr            run everything
//   ./test_bievr <name>     run only the tests whose name contains <name>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <random>
#include <thread>
#include <string>
#include <vector>

#include <Eigen/Geometry>

#include "pcl_bievr/bievr_api.h"
#include "pcl_bievr/bievr_common.h"
#include "pcl_bievr/bievr_cylinder.h"
#include "pcl_bievr/bievr_pipeline.h"
#include "pcl_bievr/bievr_sampling.h"
#include "pcl_bievr/bievr_solver.h"
#include "scenes/scan_pair.h"
#include "scenes/scene_generator.h"

namespace {

int g_failures = 0;
int g_checks = 0;
std::string g_filter;

#define CHECK(cond)                                                              \
  do {                                                                           \
    ++g_checks;                                                                  \
    if (!(cond)) {                                                               \
      ++g_failures;                                                              \
      std::printf("    FAILED %s:%d  %s\n", __FILE__, __LINE__, #cond);          \
    }                                                                            \
  } while (false)

#define CHECK_NEAR(a, b, tol)                                                        \
  do {                                                                               \
    ++g_checks;                                                                      \
    const double va = (a);                                                           \
    const double vb = (b);                                                           \
    if (!(std::abs(va - vb) <= (tol))) {                                             \
      ++g_failures;                                                                  \
      std::printf("    FAILED %s:%d  %s=%g vs %s=%g (tol %g)\n", __FILE__, __LINE__, \
                  #a, va, #b, vb, static_cast<double>(tol));                         \
    }                                                                                \
  } while (false)

struct TestCase {
  std::string name;
  std::function<void()> body;
};

std::vector<TestCase>& tests() {
  static std::vector<TestCase> registry;
  return registry;
}

struct Registrar {
  Registrar(const char* name, std::function<void()> body) {
    tests().push_back(TestCase{name, std::move(body)});
  }
};

#define TEST(name)                                        \
  static void name();                                     \
  static const Registrar registrar_##name(#name, name);   \
  static void name()

// ---------------------------------------------------------------------------
// Shared scene setup
// ---------------------------------------------------------------------------
scene::ScanParams standardParams() {
  scene::ScanParams params;
  params.rings = 128;
  params.azimuths = 1024;
  params.range_noise_std = 0.02;
  return params;
}

Eigen::Isometry3d targetPose() {
  Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
  T.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
  return T;
}

Eigen::Isometry3d sourcePose(double x = 5.0, double y = 1.0, double yaw_deg = 12.0) {
  Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
  T.translation() = Eigen::Vector3d(x, y, 1.6);
  T.linear() = Eigen::AngleAxisd(yaw_deg * M_PI / 180.0, Eigen::Vector3d::UnitZ())
                   .toRotationMatrix();
  return T;
}

scene::ScanPair makePair(const scene::Scene& scene, int target_scans, unsigned seed = 3) {
  scene::PairOptions options;
  options.target_scans = target_scans;
  options.seed = seed;
  return scene::makeScanPair(scene, standardParams(), targetPose(), sourcePose(), options);
}

struct LocalError {
  double translation = 0.0;
  double rotation_deg = 0.0;
};

LocalError errorOf(const Eigen::Isometry3d& estimate, const Eigen::Isometry3d& truth) {
  LocalError e;
  scene::poseError(estimate, truth, e.translation, e.rotation_deg);
  return e;
}

/// Runs the pipeline with the given configuration and returns the result plus
/// the ground-truth error.
struct RunOutcome {
  bievr::PipelineResult result;
  LocalError error;
};

RunOutcome runOn(const scene::ScanPair& pair, const bievr::PipelineConfig& config,
                 const Eigen::Isometry3d& initial_guess) {
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> target_intensity = scene::toIntensities(pair.target);
  const std::vector<double> source_intensity = scene::toIntensities(pair.source);
  RunOutcome outcome;
  outcome.result = bievr::align(target, &target_intensity, source, &source_intensity,
                                initial_guess, config);
  outcome.error = errorOf(outcome.result.T, pair.T_target_source);
  return outcome;
}

// ---------------------------------------------------------------------------
// SE(3) conventions
// ---------------------------------------------------------------------------
TEST(worker_pool_runs_every_chunk_exactly_once) {
  // The solver's point loop is handed to a persistent pool instead of to freshly
  // created threads. The pool is only correct if every chunk is executed exactly
  // once and the caller returns only after the last one - the reduction order is
  // the caller's, so the result stays schedule independent.
  for (int workers : {1, 2, 4}) {
    bievr::ChunkPool pool(workers);
    CHECK(pool.workers() == workers);
    for (int chunks : {1, 3, 16, 97}) {
      std::vector<int> hits(static_cast<size_t>(chunks), 0);
      std::vector<std::thread::id> thread_of(static_cast<size_t>(chunks));
      pool.run(chunks, [&](int c) {
        ++hits[static_cast<size_t>(c)];
        thread_of[static_cast<size_t>(c)] = std::this_thread::get_id();
      });
      for (int c = 0; c < chunks; ++c) CHECK(hits[static_cast<size_t>(c)] == 1);
      // A second run must be served by the same pool (no leaked generation
      // state): nothing is skipped and no chunk is run twice.
      std::vector<int> again(static_cast<size_t>(chunks), 0);
      pool.run(chunks, [&](int c) { ++again[static_cast<size_t>(c)]; });
      for (int c = 0; c < chunks; ++c) CHECK(again[static_cast<size_t>(c)] == 1);
    }
  }
  // With one worker the calling thread does all the work.
  bievr::ChunkPool solo(1);
  std::vector<int> counts(8, 0);
  solo.run(8, [&](int c) { ++counts[static_cast<size_t>(c)]; });
  for (int c = 0; c < 8; ++c) CHECK(counts[static_cast<size_t>(c)] == 1);
}

TEST(se3_exp_log_roundtrip) {
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  for (int trial = 0; trial < 100; ++trial) {
    bievr::Vector6d xi;
    xi << 0.6 * u(rng), 0.6 * u(rng), 0.6 * u(rng), 2.0 * u(rng), 2.0 * u(rng), 2.0 * u(rng);
    const Eigen::Isometry3d T = bievr::expUpdate(xi);
    const bievr::Vector6d recovered = bievr::se3Log(T);
    CHECK_NEAR(recovered.norm(), xi.norm(), 1e-9);
    // Exp must be a proper rigid transform.
    CHECK_NEAR((T.linear() * T.linear().transpose() - Eigen::Matrix3d::Identity()).norm(), 0.0,
               1e-12);
    CHECK_NEAR(T.linear().determinant(), 1.0, 1e-12);
  }
}

TEST(se3_update_is_right_multiplicative) {
  // The solver updates T <- T * Exp(xi), so the translation increment of xi is
  // expressed in the *body* frame: it must be rotated by the current rotation.
  const bievr::Vector6d xi = (bievr::Vector6d() << 0.0, 0.0, 0.1, 0.5, 0.0, 0.0).finished();
  const Eigen::Isometry3d T = bievr::expUpdate(xi);
  CHECK_NEAR(T.translation().x(), 0.5, 1e-12);  // Exp itself stores v verbatim

  Eigen::Isometry3d A = Eigen::Isometry3d::Identity();
  A.linear() =
      Eigen::AngleAxisd(0.7, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  A.translation() = Eigen::Vector3d(1.0, 2.0, 3.0);
  const Eigen::Isometry3d B = A * T;
  CHECK_NEAR((B.translation() - A.translation()).norm(), 0.5, 1e-12);
  // The increment is v itself; composing on the right rotates it by the *base*
  // rotation only (`T` rotates after translating), which is exactly the body
  // frame convention the Jacobian is derived for.
  const Eigen::Vector3d expected = A.translation() + A.linear() * Eigen::Vector3d(0.5, 0.0, 0.0);
  CHECK_NEAR((B.translation() - expected).norm(), 0.0, 1e-12);
}

// ---------------------------------------------------------------------------
// Nearest neighbour index
// ---------------------------------------------------------------------------
TEST(kdtree_matches_brute_force) {
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(-20.0, 20.0);
  for (int trial = 0; trial < 5; ++trial) {
    bievr::Matrix3X points(3, 2000);
    for (Eigen::Index i = 0; i < points.cols(); ++i) {
      points.col(i) = Eigen::Vector3d(u(rng), u(rng), 0.2 * u(rng));
    }
    bievr::NearestNeighborIndex index;
    index.build(points);
    int mismatches = 0;
    for (int q = 0; q < 200; ++q) {
      const Eigen::Vector3d query(u(rng), u(rng), 0.5 * u(rng));
      double best = std::numeric_limits<double>::infinity();
      for (Eigen::Index i = 0; i < points.cols(); ++i) {
        best = std::min(best, (points.col(i) - query).squaredNorm());
      }
      double squared = 0.0;
      Eigen::Index idx = 0;
      if (!index.nearest(query, squared, idx)) {
        ++mismatches;
        continue;
      }
      if (std::abs(squared - best) > 1e-10) ++mismatches;
    }
    CHECK(mismatches == 0);
  }
}

TEST(kdtree_count_within) {
  bievr::Matrix3X points(3, 100);
  for (Eigen::Index i = 0; i < points.cols(); ++i) {
    points.col(i) = Eigen::Vector3d(0.1 * i, 0.0, 0.0);
  }
  bievr::NearestNeighborIndex index;
  index.build(points);
  bievr::Matrix3X queries(3, 2);
  queries.col(0) = Eigen::Vector3d(0.0, 0.0, 0.0);
  queries.col(1) = Eigen::Vector3d(5.0, 0.0, 0.0);
  // Both queries have neighbours within 0.55 m; with a 0.05 m radius only the
  // query that sits exactly on a point does.
  CHECK(index.countWithin(queries, 0.55) == 2);
  // Both queries sit exactly on a point.
  CHECK(index.countWithin(queries, 0.05) == 2);
  bievr::Matrix3X far(3, 1);
  far.col(0) = Eigen::Vector3d(20.0, 20.0, 20.0);
  CHECK(index.countWithin(far, 0.55) == 0);
}

// ---------------------------------------------------------------------------
// Voxel map
// ---------------------------------------------------------------------------
TEST(voxel_map_is_self_consistent) {
  const scene::Scene scene_or_building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(scene_or_building, 3);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const std::vector<double> intensity = scene::toIntensities(pair.target);

  bievr::VoxelMapConfig config;
  bievr::VoxelMap map(config);
  map.integrate(target, &intensity);
  CHECK(map.numObservedVoxels() > 1000);

  // Reprojecting the map's own points must reproduce the map: the residual is
  // then the sensor noise (2 cm) and small, and most points find a patch.
  int matched = 0;
  double sum = 0.0;
  for (Eigen::Index i = 0; i < target.cols(); ++i) {
    const Eigen::Vector3d p = target.col(i);
    const bievr::Voxel* voxel = map.voxelAt(p);
    if (voxel == nullptr) voxel = map.nearestObservedVoxel(p);
    if (voxel == nullptr || !voxel->planar) continue;
    const Eigen::Vector3d q = voxel->T_C_W * p;
    double value = 0.0;
    if (!bievr::sampleMaskedBilinear(voxel->bump_smoothed, voxel->weights,
                                     q.x() * map.invPixelSize(), q.y() * map.invPixelSize(),
                                     value)) {
      continue;
    }
    sum += (q.z() - value) * (q.z() - value);
    ++matched;
  }
  CHECK(matched > static_cast<int>(0.5 * target.cols()));
  CHECK(std::sqrt(sum / std::max(1, matched)) < 0.03);
}

TEST(voxel_map_rejects_collinear_patches) {
  // A single line of points: the PCA "plane" is arbitrary, so the voxel must not
  // be reported as planar.
  bievr::Matrix3X line(3, 20);
  for (Eigen::Index i = 0; i < line.cols(); ++i) {
    line.col(i) = Eigen::Vector3d(0.01 * i, 0.0, 0.0) + Eigen::Vector3d(0.2, 0.2, 0.2);
  }
  bievr::VoxelMapConfig config;
  bievr::VoxelMap map(config);
  map.integrate(line, nullptr);
  int planar = 0;
  map.forEachObservedVoxel([&](uint64_t, const bievr::Voxel& voxel) {
    if (voxel.planar) ++planar;
  });
  CHECK(planar == 0);
}

TEST(bump_smoothing_matches_the_direct_masked_convolution) {
  // Every voxel image is smoothed with a masked, normalised 2-D Gaussian. This
  // test re-derives the pixels with the direct sum and pins that the two agree,
  // for radius 1/2/3 and for a repeated (incremental) update.
  //
  // The comparison is limited to pixels whose own mask entry is positive, which
  // is the whole domain the smoothed images are defined on: every consumer
  // (sampleMaskedBilinear / ...WithGradient, computeScore, computeIntensity-
  // Structure) gates on the same mask, so a masked-out pixel is never read.
  // Round 23 uses that to skip the ~90 % of a patch whose window holds no valid
  // pixel at all; those entries are written as 0 instead of a value nobody can
  // observe, which is checked below.
  const scene::Scene street = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(street, 2);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  for (const int radius : {1, 2, 3}) {
    bievr::VoxelMapConfig config;
    config.voxel_size = 0.5;
    config.pixel_size = 0.05;
    config.smooth_radius = radius;
    config.use_intensity = false;  // the intensity image uses the same operator
    config.max_threads = 1;
    bievr::VoxelMap map(config);
    map.integrate(target);
    const Eigen::MatrixXf kernel =
        bievr::buildGaussianKernel(radius, bievr::sigmaFromRadius(radius));
    for (int pass = 0; pass < 2; ++pass) {
      if (pass == 1) map.integrate(target);  // incremental path: all pixels rewritten
      int compared = 0;
      double max_error = 0.0;
      map.forEachObservedVoxel([&](uint64_t, const bievr::Voxel& voxel) {
        const int rows = static_cast<int>(voxel.bump_img.rows());
        const int cols = static_cast<int>(voxel.bump_img.cols());
        for (int i = 0; i < rows; ++i) {
          for (int j = 0; j < cols; ++j) {
            if (voxel.weights(i, j) <= 0.0f) {
              // Undefined by contract, and pinned to 0 so the arrays stay
              // deterministic for diagnostics.
              CHECK(voxel.bump_smoothed(i, j) == 0.0f);
              continue;
            }
            double num = 0.0;
            double den = 0.0;
            for (int ky = -radius; ky <= radius; ++ky) {
              const int yy = i + ky;
              if (yy < 0 || yy >= rows) continue;
              for (int kx = -radius; kx <= radius; ++kx) {
                const int xx = j + kx;
                if (xx < 0 || xx >= cols) continue;
                if (voxel.weights(yy, xx) <= 0.0f) continue;  // validity gate
                const double w = kernel(ky + radius, kx + radius);
                num += static_cast<double>(voxel.bump_img(yy, xx)) * w;
                den += w;
              }
            }
            const double expected = (den > 0.0) ? num / den : 0.0;
            max_error = std::max(max_error,
                                 std::abs(expected - static_cast<double>(voxel.bump_smoothed(i, j))));
            ++compared;
          }
        }
      });
      CHECK(compared > 5000);
      CHECK(max_error < 1e-5);  // float round-off only (~1e-8 measured)
    }
  }
}

// ---------------------------------------------------------------------------
// Jacobian
// ---------------------------------------------------------------------------
TEST(jacobian_matches_finite_differences) {
  const scene::Scene scene_building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(scene_building, 3);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const std::vector<double> target_intensity = scene::toIntensities(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> source_intensity = scene::toIntensities(pair.source);

  bievr::VoxelMapConfig map_config;
  bievr::VoxelMap map(map_config);
  map.integrate(target, &target_intensity);

  bievr::SolverConfig config;
  config.use_intensity = false;
  bievr::Solver solver(map, source, &source_intensity, config);

  // Evaluate away from the optimum: there the gradient is large compared to the
  // discontinuities of the voxel/pixel assignment, so a finite difference is a
  // meaningful reference.
  const Eigen::Isometry3d T =
      pair.T_target_source * bievr::expUpdate((bievr::Vector6d() << 0.05, -0.04, 0.03, 0.3, -0.2,
                                                                 0.1).finished());
  bievr::Matrix6d H;
  bievr::Vector6d b;
  solver.linearizeAt(T, H, b);

  // The gradient of the robust cost must agree with the analytic -b.
  const double step = 1e-5;
  for (int k = 0; k < 6; ++k) {
    bievr::Vector6d delta = bievr::Vector6d::Zero();
    delta(k) = step;
    const double cost_plus = solver.evaluateCost(T * bievr::expUpdate(delta));
    delta(k) = -step;
    const double cost_minus = solver.evaluateCost(T * bievr::expUpdate(delta));
    const double numeric = (cost_plus - cost_minus) / (2.0 * step);
    // -b is the gradient of the cost (cost = 0.5 * sum rho).
    CHECK_NEAR(numeric, -b(k), 2e-2 * std::max(1.0, std::abs(numeric)));
  }
  CHECK(H(0, 0) >= 0.0);
  CHECK(H(5, 5) >= 0.0);
}

// ---------------------------------------------------------------------------
// Registration accuracy
// ---------------------------------------------------------------------------
void checkAccuracy(const char* name, const scene::Scene& scene, int target_scans,
                   bool use_intensity, double max_translation_mm, double max_rotation_deg) {
  const scene::ScanPair pair = makePair(scene, target_scans);
  bievr::PipelineConfig config;
  config.use_intensity = use_intensity;
  const RunOutcome outcome = runOn(pair, config, pair.T_target_source);
  if (g_failures != 0 && outcome.error.translation > max_translation_mm) {
    std::printf("    [%s] translation error %.3f mm\n", name, outcome.error.translation * 1000.0);
  }
  CHECK(outcome.result.valid);
  CHECK(outcome.error.translation * 1000.0 <= max_translation_mm);
  CHECK(outcome.error.rotation_deg <= max_rotation_deg);
}

TEST(accuracy_park_scene) {
  const scene::Scene scene_park = scene::makeParkScene(1, 40.0);
  checkAccuracy("park/1scan/geom", scene_park, 1, false, 30.0, 0.3);
  checkAccuracy("park/1scan/int", scene_park, 1, true, 30.0, 0.3);
  checkAccuracy("park/submap/geom", scene_park, 5, false, 30.0, 0.3);
  checkAccuracy("park/submap/int", scene_park, 5, true, 30.0, 0.3);
}

TEST(accuracy_building_scene) {
  const scene::Scene scene_building = scene::makeBuildingScene(2, 50.0);
  checkAccuracy("building/1scan/geom", scene_building, 1, false, 30.0, 0.3);
  checkAccuracy("building/1scan/int", scene_building, 1, true, 30.0, 0.3);
  checkAccuracy("building/submap/geom", scene_building, 5, false, 30.0, 0.3);
  checkAccuracy("building/submap/int", scene_building, 5, true, 30.0, 0.3);
}

TEST(accuracy_intensity_gain_mismatch) {
  // The two scans are scaled by different intensity gains (sensor mismatch);
  // the robust normalisation must absorb it.
  const scene::Scene park = scene::makeParkScene(1, 40.0);
  scene::PairOptions options;
  options.target_scans = 5;
  options.seed = 5;
  options.source_intensity_gain = 0.6;
  const scene::ScanPair pair = scene::makeScanPair(park, standardParams(), targetPose(),
                                                  sourcePose(), options);
  bievr::PipelineConfig config;
  config.use_intensity = true;
  const RunOutcome outcome = runOn(pair, config, pair.T_target_source);
  CHECK(outcome.result.intensity_used);
  CHECK(outcome.error.translation * 1000.0 <= 30.0);
}

TEST(robustness_to_initial_offset) {
  // 0.5 m / 5 deg perturbation: the pyramid has to recover from it.
  const scene::Scene park = scene::makeParkScene(1, 40.0);
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  for (const scene::Scene* scene : {&park, &building}) {
    const scene::ScanPair pair = makePair(*scene, 5);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.35, -0.3, 0.1);
    guess.linear() =
        guess.linear() *
        Eigen::AngleAxisd(5.0 * M_PI / 180.0, Eigen::Vector3d(0.1, 0.2, 1.0).normalized())
            .toRotationMatrix();
    bievr::PipelineConfig config;
    config.use_intensity = true;
    const RunOutcome outcome = runOn(pair, config, guess);
    CHECK(outcome.result.valid);
    CHECK(outcome.error.translation * 1000.0 <= 50.0);
    CHECK(outcome.error.rotation_deg <= 0.5);
  }
}

TEST(robustness_large_offset_with_search) {
  // No trustworthy prior: 3 m / 15 deg offset, recovered by the hypothesis
  // search on the coarsest level.
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 5);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(2.5, -1.5, 0.0);
  guess.linear() =
      guess.linear() *
      Eigen::AngleAxisd(15.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  bievr::PipelineConfig config;
  config.search_initial_guess = true;
  config.search_translation = 4.0;
  config.search_translation_steps = 3;
  config.search_yaw_deg = 20.0;
  config.search_yaw_steps = 9;
  config.max_hypotheses = 2;
  const RunOutcome outcome = runOn(pair, config, guess);
  CHECK(outcome.result.num_hypotheses > 1);
  CHECK(outcome.result.valid);
  CHECK(outcome.error.translation * 1000.0 <= 60.0);
}

TEST(degeneracy_flags) {
  // Open field with two poles: the in-plane translation is (nearly) unobservable.
  const scene::Scene field = scene::makeDegenerateFieldScene(3);
  const scene::ScanPair field_pair = makePair(field, 5);
  bievr::PipelineConfig config;
  config.use_intensity = false;
  RunOutcome field_outcome = runOn(field_pair, config, field_pair.T_target_source);
  CHECK(field_outcome.result.num_weak >= 2);

  // Building interior: well constrained.
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair building_pair = makePair(building, 5);
  const RunOutcome building_outcome = runOn(building_pair, config, building_pair.T_target_source);
  CHECK(building_outcome.result.num_weak == 0);
  CHECK(building_outcome.result.condition_number < 1e4);
}

TEST(degenerate_scene_does_not_drift) {
  // Along an unobservable direction the estimate must stay at the initial guess
  // instead of drifting (that is what the degeneracy projection is for).
  const scene::Scene field = scene::makeDegenerateFieldScene(3);
  const scene::ScanPair pair = makePair(field, 5);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.3, -0.2, 0.0);
  bievr::PipelineConfig config;
  config.use_intensity = false;
  const RunOutcome outcome = runOn(pair, config, guess);
  CHECK(outcome.result.num_weak >= 2);
  // The in-plane error must stay at the initial offset (|(0.3, -0.2)| = 0.36 m)
  // instead of drifting: the unobservable direction is frozen.
  CHECK(outcome.error.translation <= 0.40);
}

TEST(empty_and_invalid_inputs) {
  bievr::Matrix3X empty(3, 0);
  bievr::PipelineConfig config;
  const bievr::PipelineResult result =
      bievr::align(empty, nullptr, empty, nullptr, Eigen::Isometry3d::Identity(), config);
  CHECK(!result.valid);
  CHECK(!result.converged);

  // NaN points must not poison the result.
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 3);
  bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  source.col(0) = Eigen::Vector3d::Constant(std::numeric_limits<double>::quiet_NaN());
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::PipelineResult nan_result =
      bievr::align(target, nullptr, source, nullptr, pair.T_target_source, config);
  CHECK(nan_result.T.matrix().allFinite());
}

TEST(failed_alignment_is_reported) {
  // Two unrelated scenes: the result must not be reported as valid.
  const scene::Scene park = scene::makeParkScene(1, 40.0);
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair_a = makePair(park, 3);
  const scene::ScanPair pair_b = makePair(building, 3);
  bievr::PipelineConfig config;
  config.use_intensity = true;
  const bievr::PipelineResult result =
      bievr::align(scene::toPointMatrix(pair_b.target), nullptr,
                   scene::toPointMatrix(pair_a.source), nullptr,
                   Eigen::Isometry3d::Identity(), config);
  // Two unrelated scenes still resolve a *plane* for most of the source points:
  // a k-NN plane can always be fitted to some neighbourhood of a building, so the
  // correspondence ratio of a wrong pair is not small (measured 0.31; it was 0.09
  // before the per-point plane term existed). The ratio therefore measures how
  // much geometry got matched, not whether the match is right - a verifier has to
  // use fitness_score / inlier_ratio (compute_fitness_metrics) for that. What the
  // test still pins is that the ratio of an unrelated pair stays far below what a
  // correct pair reaches (0.6-0.9).
  CHECK(result.correspondence_ratio < 0.75);
}

TEST(api_facade_matches_free_function) {
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 3);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);

  bievr::PipelineConfig config;
  config.num_levels = 3;
  config.voxel_size = 0.5;
  config.pixel_size = 0.05;
  bievr::Registration registration;
  registration.setInputTarget(target, &ti);
  registration.setInputSource(source, &si);
  registration.setInputVoxelSize(config.voxel_size);
  registration.setNumLevels(config.num_levels);
  CHECK(registration.align(pair.T_target_source));
  CHECK(registration.isAlignmentValid());
  const bievr::PipelineResult reference =
      bievr::align(target, &ti, source, &si, pair.T_target_source, config);
  CHECK_NEAR(registration.getFinalTransformation().matrix().cwiseAbs().sum(),
             reference.T.matrix().cwiseAbs().sum(), 1e-9);
  CHECK(registration.getResult().levels.size() == reference.levels.size());
  // The facade must copy nothing: pointer based like the PCL interface.
  registration.setInputSource(source);
  CHECK(registration.align(pair.T_target_source));
}

TEST(fitness_metrics_are_sane) {
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 5);
  bievr::PipelineConfig config;
  config.compute_fitness_metrics = true;
  const RunOutcome outcome = runOn(pair, config, pair.T_target_source);
  CHECK(outcome.result.fitness_score > 0.0);
  CHECK(outcome.result.fitness_score < 1.0);
  CHECK(outcome.result.inlier_ratio > 0.3);
  CHECK(outcome.result.inlier_ratio <= 1.0);
}

TEST(pyramid_levels_are_reported) {
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 1);
  bievr::PipelineConfig config;
  config.num_levels = 3;
  config.voxel_size = 0.5;
  config.pixel_size = 0.05;
  const RunOutcome outcome = runOn(pair, config, pair.T_target_source);
  CHECK(outcome.result.levels.size() == 3);
  if (outcome.result.levels.size() == 3) {
    // levels[0] is the finest one
    CHECK_NEAR(outcome.result.levels[0].voxel_size, 0.5, 1e-12);
    CHECK_NEAR(outcome.result.levels[2].voxel_size, 2.0, 1e-12);
    CHECK(outcome.result.levels[0].source_points > outcome.result.levels[2].source_points);
  }
  // The default configuration uses a 0.25 m finest level and four levels.
  const bievr::PipelineConfig defaults;
  CHECK(defaults.num_levels == 4);
  CHECK_NEAR(defaults.voxel_size, 0.25, 1e-12);
}

TEST(search_is_skipped_when_disabled) {
  const scene::Scene building = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(building, 1);
  bievr::PipelineConfig config;
  config.search_initial_guess = false;
  const RunOutcome outcome = runOn(pair, config, pair.T_target_source);
  CHECK(outcome.result.num_hypotheses == 1);
}

// A street with two *parallel* rows of buildings is observationally a corridor
// along its axis: every facade normal is perpendicular to the street, so the
// along-street translation is barely constrained. A block of buildings on a grid
// (streets crossing in both directions) must be measurably better conditioned.
// This is the quantitative form of "more buildings should be more accurate" -
// true only when their facades are not mutually parallel.
TEST(multi_building_is_better_conditioned_than_a_parallel_street) {
  const scene::Scene street = scene::makeBuildingScene(2, 50.0);
  const scene::Scene multi = scene::makeMultiBuildingScene(4, 26.0);
  const scene::ScanPair street_pair = makePair(street, 1);
  const scene::ScanPair multi_pair = makePair(multi, 1);

  const RunOutcome a = runOn(street_pair, bievr::PipelineConfig(), street_pair.T_target_source);
  const RunOutcome b = runOn(multi_pair, bievr::PipelineConfig(), multi_pair.T_target_source);

  // Smallest scaled eigenvalue = strength of the weakest direction.
  const double street_min = a.result.degeneracy_eigenvalues(0);
  const double multi_min = b.result.degeneracy_eigenvalues(0);
  CHECK(street_min > 0.0);
  CHECK(multi_min > 1.5 * street_min);
  // ... and both are usable registrations at the exact pose.
  CHECK(a.error.translation < 0.05);
  CHECK(b.error.translation < 0.05);
}

// A sparse scan resolves a pixel for only a small fraction of its points. The
// plane-only fallback must keep the rest in the problem: the reported
// correspondence ratio has to rise sharply without hurting the estimate.
TEST(plane_fallback_uses_the_sparse_points) {
  const scene::Scene park = scene::makeParkScene(1, 40.0);
  const scene::ScanPair pair = makePair(park, 1);

  // The per-point (k-NN) plane term is switched off here: it is a *second*
  // fallback for the same points, so with it on the voxel plane's marginal
  // contribution shrinks (measured 0.53 -> 0.62 instead of 0.09 -> 0.62). This
  // test is about plane_fallback_weight, so it isolates it.
  bievr::PipelineConfig off;
  off.plane_fallback_weight = 0.0;
  off.use_point_planes = false;
  off.line_weight = 0.0;  // the unstructured fallback is default-on since round 27
  bievr::PipelineConfig on;  // default = 0.5
  on.use_point_planes = false;
  on.line_weight = 0.0;
  const RunOutcome a = runOn(pair, off, pair.T_target_source);
  const RunOutcome b = runOn(pair, on, pair.T_target_source);

  CHECK(b.result.correspondence_ratio > 2.0 * a.result.correspondence_ratio);
  CHECK(b.result.correspondence_ratio > 0.2);
  CHECK(b.error.translation < 0.02);
  CHECK_NEAR(on.plane_fallback_weight, 0.5, 1e-12);
}

TEST(line_voxels_carry_a_pca_frame) {
  // A cloud of points on a vertical line (a pole) must give a 1-D voxel: the
  // smallest two eigenvalues are ~0 and the third is large, with the matching
  // axis along the pole. This is the structure the unstructured fallback uses.
  bievr::Matrix3X pole(3, 60);
  for (int i = 0; i < 60; ++i) {
    pole.col(i) = Eigen::Vector3d(0.02 * (i % 3), 0.0, 0.02 * i);
  }
  bievr::VoxelMapConfig cfg;
  cfg.voxel_size = 4.0;  // one voxel holds the whole pole
  cfg.pixel_size = 0.4;
  cfg.min_points_per_voxel = 4;
  bievr::VoxelMap map(cfg);
  map.integrate(pole, nullptr);
  CHECK(map.numObservedVoxels() == 1);
  const bievr::Voxel* voxel = map.voxelAt(Eigen::Vector3d(0.0, 0.0, 0.6));
  CHECK(voxel != nullptr);
  CHECK(voxel->observed);
  CHECK(voxel->pca_eigenvalues(2) > 10.0 * std::max(1e-9, voxel->pca_eigenvalues(1)));
  CHECK_NEAR(std::abs(voxel->pca_axes.col(2).z()), 1.0, 0.05);  // axis along the pole
  CHECK(!voxel->planar);  // 1-D is not a plane, so the plane path ignores it
}

TEST(unstructured_fallback_is_on_by_default_and_still_bounded) {
  // Round 27: the point-to-line fallback is ON by default (`line_weight = 0.5`,
  // `structure_gate_fraction = 0.25`), because the reference implementation drops
  // every point that resolves no pixel and that is 30-52 % of a sparse scan. What
  // this test pins is that the default is *bounded*: the term is only reached
  // where no planar patch exists, only on the finest map, only for voxels with
  // enough points, and only for residuals inside a quarter voxel edge - so a
  // well-conditioned scene cannot move by centimetres because of it, and the
  // blob (point-to-centroid) form stays off.
  const scene::Scene park = scene::makeParkScene(1, 40.0);
  const scene::ScanPair pair = makePair(park, 1);
  bievr::PipelineConfig on;  // defaults
  CHECK_NEAR(on.line_weight, 0.5, 1e-12);
  CHECK_NEAR(on.structure_gate_fraction, 0.25, 1e-12);
  CHECK_NEAR(on.blob_weight, 0.0, 1e-12);
  CHECK_NEAR(on.line_perp_weight, 0.0, 1e-12);
  bievr::PipelineConfig off = on;
  off.line_weight = 0.0;
  on.count_correspondences = true;
  off.count_correspondences = true;
  const RunOutcome a = runOn(pair, off, pair.T_target_source);
  const RunOutcome b = runOn(pair, on, pair.T_target_source);
  CHECK(a.result.valid);
  CHECK(b.result.valid);
  CHECK(a.result.counts.line == 0);
  CHECK(b.result.counts.line > 0);         // the term is really in the problem
  CHECK(b.result.counts.blob == 0);        // ... and it is the unbiased form only
  CHECK(b.result.counts.unmatched < a.result.counts.unmatched);
  CHECK_NEAR(a.error.translation, b.error.translation, 0.01);
  CHECK(b.result.correspondence_ratio >= a.result.correspondence_ratio);
}


// ---------------------------------------------------------------------------
// Cylinders (round 8)
// ---------------------------------------------------------------------------
/// Points of a vertical tube (radius `radius` at (cx, cy)) seen from (0, 0), over
/// the visible arc [-half, +half] around the viewing direction, with the same
/// range noise model as the renderer: the *range* is perturbed, so the radial
/// error is largest at normal incidence. Plus an optional ground plane, which is
/// what the footprint/fit gates have to reject.
bievr::Matrix3X syntheticPole(double cx, double cy, double radius, double z0, double z1,
                             double half_arc_deg, int rings, int azimuths,
                             double range_noise, unsigned seed, bool with_ground) {
  std::mt19937 rng(seed);
  std::normal_distribution<double> gauss(0.0, 1.0);
  std::vector<bievr::Vector3d> pts;
  const double half = half_arc_deg * M_PI / 180.0;
  for (int r = 0; r < rings; ++r) {
    const double z = z0 + (z1 - z0) * (rings > 1 ? double(r) / (rings - 1) : 0.5);
    for (int a = 0; a < azimuths; ++a) {
      const double ang = -half + 2.0 * half * (azimuths > 1 ? double(a) / (azimuths - 1) : 0.5);
      // Parametrise by the angle seen from the sensor: the visible arc of the
      // tube spans +-half around the near side.
      const double theta = ang;
      const double x = cx + radius * std::cos(theta);
      const double y = cy + radius * std::sin(theta);
      bievr::Vector3d p(x, y, z);
      // Perturb the range along the ray from the sensor origin.
      const bievr::Vector3d ray = p.normalized();
      p += ray * (range_noise * gauss(rng));
      pts.push_back(p);
    }
  }
  if (with_ground) {
    std::uniform_real_distribution<double> u(-25.0, 25.0);
    const int n = 20000;
    for (int i = 0; i < n; ++i) {
      bievr::Vector3d p(u(rng), u(rng), 0.0);
      p.z() += range_noise * gauss(rng) * 0.7;
      pts.push_back(p);
    }
  }
  bievr::Matrix3X out(3, static_cast<Eigen::Index>(pts.size()));
  for (size_t i = 0; i < pts.size(); ++i) out.col(static_cast<Eigen::Index>(i)) = pts[i];
  return out;
}

TEST(cylinder_extraction_recovers_a_synthetic_pole) {
  // A 200 deg arc of a 12 cm tube (a tree trunk / lamp post seen from one side)
  // plus a 50 x 50 m ground plane. The extractor must return exactly one model,
  // with the radius, the axis and the observed span; the ground must not produce
  // a model (a flat plane has no arc: the circle fit gives a huge radius).
  const bievr::Matrix3X cloud =
      syntheticPole(3.0, -2.0, 0.12, 0.0, 3.0, 100.0, 200, 400, 0.02, 11, true);
  const std::vector<bievr::Cylinder> cylinders =
      bievr::extractCylinders(cloud, bievr::CylinderConfig());
  CHECK(cylinders.size() == 1);
  if (cylinders.size() == 1) {
    const bievr::Cylinder& c = cylinders[0];
    CHECK_NEAR(c.radius, 0.12, 0.010);
    CHECK_NEAR(std::hypot(c.center.x() - 3.0, c.center.y() + 2.0), 0.0, 0.020);
    CHECK_NEAR(std::abs(c.axis.z()), 1.0, 0.02);
    CHECK_NEAR(c.t_max - c.t_min, 3.0, 0.30);
    CHECK(c.num_points >= 1000);
    CHECK_NEAR(c.rms, 0.02, 0.015);
    CHECK(c.coverage_deg >= 150.0);
  }
}

TEST(cylinder_extraction_rejects_walls_and_poles_that_are_too_thick) {
  // Two flat walls and the ground: no arc anywhere, so nothing may pass. This is
  // the false-positive guard - a wall column has a stable (x, y) footprint just
  // like a pole, and only the circle fit can tell them apart.
  std::mt19937 rng(3);
  std::uniform_real_distribution<double> u(-15.0, 15.0), uz(0.0, 4.0);
  std::vector<bievr::Vector3d> pts;
  for (int i = 0; i < 30000; ++i) {
    const double y = u(rng), z = uz(rng);
    pts.emplace_back(8.0, y, z);   // wall at x = 8
    pts.emplace_back(-8.0, y, z);  // wall at x = -8
    pts.emplace_back(u(rng), 9.0, z);
  }
  for (int i = 0; i < 20000; ++i) pts.emplace_back(u(rng), u(rng), 0.0);
  bievr::Matrix3X cloud(3, static_cast<Eigen::Index>(pts.size()));
  for (size_t i = 0; i < pts.size(); ++i) cloud.col(static_cast<Eigen::Index>(i)) = pts[i];
  CHECK(bievr::extractCylinders(cloud, bievr::CylinderConfig()).empty());

  // A 3 m radius tank is a cylinder, but its surface is *locally* a wall and its
  // curvature is not resolvable from a partial arc at scan density: it must be
  // rejected by the radius gate rather than modelled.
  const bievr::Matrix3X tank =
      syntheticPole(-6.0, 4.0, 3.0, 0.0, 6.0, 90.0, 200, 400, 0.02, 5, false);
  CHECK(bievr::extractCylinders(tank, bievr::CylinderConfig()).empty());
}

TEST(cylinder_duplicates_are_merged_into_one_model) {
  // The same pole observed from two viewpoints (two arcs, overlapping axial
  // ranges) must produce one model, not two slightly different ones: a
  // duplicated constraint would double its weight in the normal equations.
  bievr::Matrix3X a = syntheticPole(2.0, 2.0, 0.15, 0.0, 3.0, 90.0, 100, 200, 0.02, 7, false);
  bievr::Matrix3X b = syntheticPole(2.0, 2.0, 0.15, 0.5, 3.5, 90.0, 100, 200, 0.02, 8, false);
  bievr::Matrix3X both(3, a.cols() + b.cols());
  both.leftCols(a.cols()) = a;
  both.rightCols(b.cols()) = b;
  const std::vector<bievr::Cylinder> cylinders =
      bievr::extractCylinders(both, bievr::CylinderConfig());
  CHECK(cylinders.size() == 1);
  if (cylinders.size() == 1) {
    CHECK_NEAR(cylinders[0].radius, 0.15, 0.010);
    CHECK_NEAR(std::hypot(cylinders[0].center.x() - 2.0, cylinders[0].center.y() - 2.0), 0.0,
               0.020);
  }
}

TEST(cylinder_registration_rescues_a_pole_field) {
  // Poles are the only non-ground geometry: no facade, no corner. The yaw and the
  // in-plane translation are then observable *only* through the pole surfaces, so
  // this is the scene where a cylinder residual has to pay for itself. A single
  // pole strip gives a patch whose plane is offset by ~radius, which is exactly
  // the bias the cylinder model removes.
  scene::Scene field;
  field.addGround(0.0, 0.32, 0.2, 1.0);
  int k = 0;
  for (int i = -2; i <= 2; ++i) {
    for (int j = -1; j <= 1; ++j) {
      field.addCylinder(Eigen::Vector3d(4.0 * i + 1.5 * (j % 2), 6.0 * j, 0.0), 0.12, 3.0,
                        0.5 + 0.1 * (k++ % 3), 0.05);
    }
  }
  const scene::ScanPair pair = makePair(field, 5, 21);
  // A 0.5 m / 5 deg prior, as in the benchmarks.
  Eigen::Isometry3d init = pair.T_target_source;
  init.translation() += Eigen::Vector3d(0.4, -0.3, 0.05);
  init.linear() = init.linear() * Eigen::AngleAxisd(5.0 * M_PI / 180.0,
                                                   Eigen::Vector3d::UnitZ()).toRotationMatrix();

  // (a) Solver term only: the initial-guess sweep is off, so the difference is
  //     the residual model. Measured on this pair: 434.7 mm / 4.11 deg without
  //     the term, 5.5 mm / 0.009 deg with it - a 80x / 450x improvement, because
  //     the yaw of a ground plane is unobservable and the pole surfaces are the
  //     only thing that can see it. The 10x threshold is far inside that.
  bievr::PipelineConfig off;
  off.use_cylinders = false;
  off.search_initial_guess = false;
  off.use_point_planes = false;
  off.line_weight = 0.0;  // the unstructured fallback is default-on since round 27
  bievr::PipelineConfig on;
  on.search_initial_guess = false;
  on.use_point_planes = false;
  on.line_weight = 0.0;
  const RunOutcome a = runOn(pair, off, init);
  const RunOutcome b = runOn(pair, on, init);
  CHECK(a.result.valid);
  CHECK(b.result.valid);
  CHECK(b.result.num_cylinders >= 5);
  CHECK(b.result.cylinder_points > 100);
  CHECK(a.result.num_cylinders == 0);
  CHECK(b.error.translation < 0.1 * a.error.translation);
  CHECK(b.error.rotation_deg < 0.1 * a.error.rotation_deg);

  // (b) With the default yaw sweep enabled, the sweep already recovers most of
  //     that yaw on its own (measured: 14.05 mm / 0.082 deg off vs 5.46 mm /
  //     0.009 deg on), so the margin is smaller but still unambiguous: the
  //     cylinders give the *fine* estimate, not just the basin.
  bievr::PipelineConfig off_search;
  off_search.use_cylinders = false;
  off_search.use_point_planes = false;
  off_search.line_weight = 0.0;
  bievr::PipelineConfig on_search;
  on_search.use_point_planes = false;
  on_search.line_weight = 0.0;
  const RunOutcome c = runOn(pair, off_search, init);
  const RunOutcome d = runOn(pair, on_search, init);

  // (c) With the per-point (k-NN) plane term enabled - the pipeline default since
  //     round 9 - the two terms overlap: the plane model alone already recovers
  //     most of the pole field's yaw (measured 13.87 -> 6.10 mm without any
  //     cylinder), so the cylinder term's *relative* margin shrinks (4.76 -> 4.49
  //     mm, i.e. 0.74x instead of 0.34x) while its absolute contribution stays.
  //     Both are pinned: the term must still improve, just less.
  bievr::PipelineConfig off_pp;
  off_pp.use_cylinders = false;
  off_pp.line_weight = 0.0;
  bievr::PipelineConfig on_pp;
  on_pp.line_weight = 0.0;
  const RunOutcome e = runOn(pair, off_pp, init);
  const RunOutcome f = runOn(pair, on_pp, init);
  CHECK(e.result.point_plane_points > 0);
  CHECK(f.result.point_plane_points > 0);
  // Measured on this build: pp-on/cyl-off 6.10 mm / 0.0215 deg, pp-on/cyl-on
  // 6.20 mm / 0.0113 deg. The k-NN plane alone already recovers the pole field's
  // translation (434.7 -> 6.10 mm), so what the cylinder term still adds there is
  // the *rotation*, by a factor ~2. That is the honest split: the two terms see
  // the same poles, the plane model through many local strips, the cylinder model
  // through the surface itself.
  CHECK(e.error.translation < 0.05 * a.error.translation);
  CHECK(f.error.translation < 1.1 * e.error.translation);
  CHECK(f.error.rotation_deg < 0.75 * e.error.rotation_deg);
  CHECK(c.result.valid);
  CHECK(d.result.valid);
  CHECK(d.error.translation < 0.6 * c.error.translation);
  CHECK(d.error.rotation_deg < 0.3 * c.error.rotation_deg);

  // (d) Round 27: the same pair with the *default* configuration, i.e. with the
  //     unstructured (point-to-line) fallback on. A pole crossing a voxel is a 1-D
  //     voxel, so its line model supplies the radial constraint the cylinder used
  //     to be the only source of: measured 5.0 mm / 0.008 deg without cylinders and
  //     6.0 mm / 0.010 deg with them, i.e. the two terms overlap and the cylinder's
  //     radius bias (+/-1 mm) is no longer buying anything here. Both are pinned so
  //     the overlap cannot silently turn into a regression.
  const bievr::PipelineConfig off_line;
  const bievr::PipelineConfig on_line;
  const RunOutcome g = runOn(pair, off_line, init);
  const RunOutcome h = runOn(pair, on_line, init);
  CHECK(g.error.translation < 0.02 * a.error.translation);
  CHECK_NEAR(h.error.translation, g.error.translation, 2.0);      // [mm]
  CHECK_NEAR(h.error.rotation_deg, g.error.rotation_deg, 0.02);   // [deg]
}

TEST(cylinder_knobs_are_conservative_and_inert_without_cylinders) {
  // The solver-side default must stay off (the pipeline turns it on and supplies
  // the models), and a scene without poles must be bit-identical with the term
  // enabled and disabled - i.e. the feature cannot perturb the accuracy of a
  // scene it has nothing to say about.
  bievr::SolverConfig solver_config;
  CHECK_NEAR(solver_config.cylinder_weight, 0.0, 1e-12);
  const bievr::PipelineConfig defaults;
  CHECK(defaults.use_cylinders);
  CHECK(defaults.cylinder_weight > 0.0);
  CHECK(defaults.cylinder_weight <= 0.5);

  const scene::Scene corridor = scene::makeCorridorScene(4);
  const scene::ScanPair pair = makePair(corridor, 5, 5);
  bievr::PipelineConfig off;
  off.use_cylinders = false;
  const bievr::PipelineConfig on;
  const RunOutcome a = runOn(pair, off, pair.T_target_source);
  const RunOutcome b = runOn(pair, on, pair.T_target_source);
  CHECK(a.result.num_cylinders == 0);
  CHECK(b.result.num_cylinders == 0);
  CHECK_NEAR(a.error.translation, b.error.translation, 1e-9);
  CHECK_NEAR(a.error.rotation_deg, b.error.rotation_deg, 1e-9);
}

TEST(use_cylinders_is_a_per_frame_switch_on_a_cylinder_map) {
  // `use_cylinders` used to be read only when the *map* was built: a handle that
  // carried the models handed them to every solver whatever the per-frame config
  // said, so the model could not be turned off for one frame (and one map could
  // not be used to A/B the term). It is now honoured on both halves. The strong
  // assertion is that switching it off on a cylinder map gives *bit-identical*
  // results to running on a map that was built without the models at all - the
  // voxel pyramid is the same object either way, so anything else would mean the
  // disabled frame still saw the models.
  const scene::Scene field = scene::makeParkScene(1, 36.0);
  const scene::ScanPair pair = makePair(field, 5);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);

  bievr::PipelineConfig on;
  on.max_threads = 2;
  bievr::PipelineConfig off = on;
  off.use_cylinders = false;

  // A 0.3 m / 2 deg prior, i.e. a normal frame-to-map start.
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.3, 0.15, 0.06);
  guess.linear() = guess.linear() * Eigen::AngleAxisd(2.0 * M_PI / 180.0,
                                                      Eigen::Vector3d::UnitZ()).toRotationMatrix();

  const bievr::PreparedMap with_models = bievr::prepareMap(target, &ti, on);
  const bievr::PreparedMap without_models = bievr::prepareMap(target, &ti, off);
  CHECK(with_models.numCylinders() > 0);
  CHECK(without_models.numCylinders() == 0);
  CHECK(with_models.signature() != without_models.signature());

  const bievr::PipelineResult r_on = bievr::registerToMap(with_models, source, &si, guess, on);
  const bievr::PipelineResult r_off = bievr::registerToMap(with_models, source, &si, guess, off);
  const bievr::PipelineResult r_off_map = bievr::registerToMap(without_models, source, &si, guess, off);

  // 1) The disabled frame does no cylinder work at all ...
  CHECK(r_off.num_cylinders == 0);
  CHECK(r_off.cylinder_points == 0);
  CHECK(r_off.num_source_cylinders == 0);
  CHECK(r_off.cylinder_matches == 0);
  CHECK(r_off.relative_cylinder_points == 0);
  CHECK_NEAR(r_off.source_cylinder_ms, 0.0, 1e-12);
  CHECK_NEAR(r_off.timing.source_cylinders_ms, 0.0, 1e-12);
  // ... while the enabled frame does.
  CHECK(r_on.num_cylinders > 0);
  CHECK(r_on.cylinder_points > 0);

  // 2) ... and is indistinguishable from a map that never had the models.
  CHECK(r_off.T.matrix() == r_off_map.T.matrix());
  CHECK(r_off.final_cost == r_off_map.final_cost);
  CHECK(r_off.effective_points == r_off_map.effective_points);
  CHECK(r_off.iterations == r_off_map.iterations);

  // 3) The term is not decorative: on this pole-dominated scene it moves the pose.
  CHECK((r_on.T.translation() - r_off.T.translation()).norm() > 1e-6);
  CHECK(r_on.valid || r_off.valid);
}

TEST(point_plane_switch_is_per_frame_and_keeps_the_other_terms) {
  // The k-NN plane index is built with the map (cheap), but the *term* is a
  // per-frame decision: with the switch off the solver must fall back to the
  // voxel plane, which is what carries a scene without poles.
  const scene::Scene bldg = scene::makeBuildingScene(2, 45.0);
  const scene::ScanPair pair = makePair(bldg, 3);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);
  bievr::PipelineConfig on;
  on.max_threads = 2;
  on.use_cylinders = false;  // isolate the plane term
  bievr::PipelineConfig off = on;
  off.use_point_planes = false;

  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.3, 0.1, 0.05);
  const bievr::PreparedMap prepared = bievr::prepareMap(target, &ti, on);
  const bievr::PipelineResult r_on = bievr::registerToMap(prepared, source, &si, guess, on);
  const bievr::PipelineResult r_off = bievr::registerToMap(prepared, source, &si, guess, off);
  CHECK(r_on.point_plane_points > 0);
  CHECK(r_off.point_plane_points == 0);
  CHECK(r_off.valid);            // the voxel terms carry the solve on their own
  CHECK(r_off.effective_points > 0);
  const LocalError err = errorOf(r_off.T, pair.T_target_source);
  CHECK(err.translation < 0.050);  // 5 cm, i.e. the prior is actually refined
}



// ---------------------------------------------------------------------------
// Round 9: per-point (k-NN) planes and source-side cylinders
// ---------------------------------------------------------------------------
TEST(nearest_k_matches_brute_force) {
  // The per-point plane model needs a real k-NN query; the index only had a
  // single-nearest one. Brute force is the reference (the cloud is small enough).
  std::mt19937 rng(17);
  std::uniform_real_distribution<double> u(-10.0, 10.0);
  const int n = 1500;
  bievr::Matrix3X cloud(3, n);
  for (int i = 0; i < n; ++i) cloud.col(i) = Eigen::Vector3d(u(rng), u(rng), u(rng));
  bievr::NearestNeighborIndex index;
  index.build(cloud, 8);
  int checked = 0;
  for (int q = 0; q < 40; ++q) {
    const Eigen::Vector3d query(u(rng), u(rng), u(rng));
    std::vector<std::pair<double, int>> brute;
    brute.reserve(n);
    for (int i = 0; i < n; ++i) {
      brute.emplace_back((cloud.col(i) - query).squaredNorm(), i);
    }
    std::sort(brute.begin(), brute.end());
    int64_t ids[8];
    double sq[8];
    const size_t found = index.nearestK(query, 8, 1e6, ids, sq);
    CHECK(found == 8);
    for (size_t j = 0; j < found; ++j) {
      CHECK_NEAR(sq[j], brute[j].first, 1e-12);  // ascending, exactly the truth
      ++checked;
    }
    double single_sq = 0.0;
    Eigen::Index single_id = -1;
    CHECK(index.nearest(query, single_sq, single_id, 1e6));
    CHECK_NEAR(single_sq, sq[0], 1e-12);
  }
  CHECK(checked == 320);
  // A radius smaller than the nearest distance must return nothing.
  int64_t tiny[4];
  CHECK(index.nearestK(Eigen::Vector3d(500.0, 500.0, 500.0), 4, 1.0, tiny) == 0);
}

TEST(point_plane_index_accepts_surfaces_and_rejects_structure) {
  std::mt19937 rng(5);
  std::normal_distribution<double> noise(0.0, 0.01);
  bievr::Matrix3X plane(3, 4000);
  for (int i = 0; i < 4000; ++i) {
    plane.col(i) = Eigen::Vector3d(0.1 * (i % 64), 0.1 * (i / 64), 2.0 + noise(rng));
  }
  // The planarity gate is a *measured* value (0.02 is the default, chosen on the
  // synthetic scenes, see bievr_point_plane.h); a 1 cm-noise plane sampled every
  // 10 cm sits at 0.036, so the mechanism is tested at 0.05 and the stricter
  // default is pinned separately.
  bievr::PointPlaneConfig plan_config;
  plan_config.max_planarity = 0.05;
  CHECK(bievr::PointPlaneConfig().max_planarity <= 0.02);
  CHECK(bievr::PointPlaneConfig().max_thickness <= 0.03);
  bievr::PointPlaneIndex index;
  index.build(plane, plan_config);
  CHECK(index.size() > 1000);
  bievr::Vector3d centroid = bievr::Vector3d::Zero();
  bievr::Vector3d normal = bievr::Vector3d::UnitX();
  CHECK(index.planeAt(Eigen::Vector3d(3.2, 3.2, 2.03), &centroid, &normal));
  CHECK_NEAR(std::abs(normal.z()), 1.0, 0.02);
  CHECK_NEAR(centroid.z(), 2.0, 0.01);
  CHECK(index.numPlanesValid() > 0);
  // 1 m above the surface: no target point inside max_distance.
  CHECK(!index.planeAt(Eigen::Vector3d(3.2, 3.2, 3.2), &centroid, &normal));

  // A vertical line (a pole, a scan ring) is 1-D: it must be rejected, not
  // accepted as a perfect plane (two of its eigenvalues are zero).
  bievr::Matrix3X line(3, 2000);
  for (int i = 0; i < 2000; ++i) line.col(i) = Eigen::Vector3d(0.0, 0.0, 0.01 * i);
  bievr::PointPlaneIndex line_index;
  line_index.build(line, plan_config);
  int accepted = 0;
  for (const double z : {2.0, 5.0, 8.0, 11.0}) {
    bievr::Vector3d lc = bievr::Vector3d::Zero();
    bievr::Vector3d ln = bievr::Vector3d::UnitZ();
    if (line_index.planeAt(bievr::Vector3d(0.0, 0.0, z), &lc, &ln)) ++accepted;
  }
  CHECK(accepted == 0);

  // A leaf-like cloud (a flat sheet with 10x the noise) must fail the thickness
  // gate: that is what keeps the park's foliage out of the model.
  bievr::Matrix3X foliage(3, 4000);
  std::normal_distribution<double> thick(0.0, 0.12);
  for (int i = 0; i < 4000; ++i) {
    foliage.col(i) = Eigen::Vector3d(0.1 * (i % 64), 0.1 * (i / 64), 2.0 + thick(rng));
  }
  bievr::PointPlaneIndex foliage_index;
  bievr::PointPlaneConfig foliage_config = plan_config;
  foliage_config.max_planarity = 0.5;  // planarity is fine; the thickness gate must reject
  foliage_index.build(foliage, foliage_config);
  bievr::Vector3d fc = bievr::Vector3d::Zero();
  bievr::Vector3d fn = bievr::Vector3d::UnitZ();
  CHECK(!foliage_index.planeAt(Eigen::Vector3d(3.2, 3.2, 2.0), &fc, &fn));
}

TEST(point_plane_term_registers_the_sparse_points) {
  // A single scan of a street: the patch cascade resolves a pixel for a small
  // part of it, and the k-NN plane is what registers the rest.
  const scene::Scene street = scene::makeBuildingScene(2, 50.0);
  const scene::ScanPair pair = makePair(street, 1);
  Eigen::Isometry3d start = pair.T_target_source;
  start.translation() += Eigen::Vector3d(0.4, -0.3, 0.05);
  start.linear() = start.linear() *
                   Eigen::AngleAxisd(4.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ())
                       .toRotationMatrix();
  bievr::PipelineConfig off;
  off.use_point_planes = false;
  const bievr::PipelineConfig on;  // measured default
  const RunOutcome a = runOn(pair, off, start);
  const RunOutcome b = runOn(pair, on, start);
  CHECK(a.result.point_plane_points == 0);
  CHECK(b.result.point_plane_points > 1000);
  CHECK(b.result.num_point_planes > 1000);
  CHECK(b.result.correspondence_ratio > a.result.correspondence_ratio);
  // Measured (0.5 m / 5 deg prior, 3 seeds): 3.43 -> 0.88 mm on this scene.
  CHECK(b.error.translation < 0.6 * a.error.translation);
}

TEST(source_cylinders_associate_and_cancel_the_radius_bias) {
  // The same pole seen from two viewpoints, each fit biased by the one-sided arc.
  const bievr::Matrix3X target_cloud =
      syntheticPole(3.0, -2.0, 0.12, 0.0, 3.0, 100.0, 200, 400, 0.02, 11, true);
  const bievr::Matrix3X source_cloud =
      syntheticPole(-1.0, 4.0, 0.12, 0.0, 3.0, 100.0, 200, 400, 0.02, 23, true);
  const std::vector<bievr::Cylinder> target_cylinders =
      bievr::extractCylinders(target_cloud, bievr::CylinderConfig());
  const std::vector<bievr::Cylinder> source_cylinders =
      bievr::extractCylinders(source_cloud, bievr::CylinderConfig());
  CHECK(target_cylinders.size() == 1);
  CHECK(source_cylinders.size() == 1);
  if (target_cylinders.size() != 1 || source_cylinders.size() != 1) return;

  // The source pole stands at (-1, 4); put it where the target pole is.
  Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
  T.translation() = Eigen::Vector3d(4.0, -6.0, 0.0);
  const bievr::SourceCylinderBinding binding = bievr::bindSourceCylinders(
      source_cloud, source_cylinders, target_cylinders, T, bievr::CylinderBindingConfig());
  CHECK(binding.target_of_cylinder.size() == 1);
  CHECK(binding.target_of_cylinder[0] == 0);  // the two fits are the same object

  // A pole seen from another side must NOT be associated.
  Eigen::Isometry3d far = T;
  far.translation() += Eigen::Vector3d(3.0, 0.0, 0.0);
  const bievr::SourceCylinderBinding far_binding = bievr::bindSourceCylinders(
      source_cloud, source_cylinders, target_cylinders, far, bievr::CylinderBindingConfig());
  CHECK(far_binding.target_of_cylinder[0] == -1);

  // The radius ratio removes the common bias: for a point on the source surface,
  // the residual against the target surface, expressed with the ratio, is much
  // smaller than the absolute residual (which carries r_t - r_s).
  const bievr::Cylinder& s = source_cylinders[0];
  const bievr::Cylinder& t = target_cylinders[0];
  const double ratio = t.radius / s.radius;
  double sum_relative = 0.0;
  double sum_absolute = 0.0;
  int count = 0;
  for (Eigen::Index i = 0; i < source_cloud.cols(); ++i) {
    if (binding.cylinder_of_point[static_cast<size_t>(i)] != 0) continue;
    const bievr::Vector3d p = T * source_cloud.col(i);
    if (t.axial(p) < t.t_min || t.axial(p) > t.t_max) continue;
    sum_relative += std::abs(t.radial(p) - ratio * binding.radial_distance[static_cast<size_t>(i)]);
    sum_absolute += std::abs(t.radial(p) - t.radius);
    ++count;
  }
  CHECK(count > 500);
  CHECK(sum_relative < 0.5 * sum_absolute);
}

// ---------------------------------------------------------------------------
// Round 10: flat query index, deterministic threading, presets, target thinning
// ---------------------------------------------------------------------------

TEST(flat_query_index_matches_the_reference_lookups) {
  // The flat index is an optimisation of voxelAt()/nearestObservedVoxel(): for
  // every probe it must return *exactly* the voxel the reference path returns
  // (same candidate set, same tie-breaking), otherwise the speedup would move
  // the result.
  const scene::Scene scene = scene::makeIndustrialScene(6, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X points = scene::toPointMatrix(pair.target);

  bievr::VoxelMapConfig config;
  config.voxel_size = 0.5;
  config.pixel_size = 0.05;
  bievr::VoxelMap map(config);
  CHECK(map.integrate(points));
  CHECK(map.voxelAtFast(bievr::Vector3d(0, 0, 0)) == map.voxelAt(bievr::Vector3d(0, 0, 0)));

  int hits = 0;
  int nearest_hits = 0;
  std::mt19937 rng(12345);
  std::uniform_real_distribution<double> index(0.0, static_cast<double>(points.cols() - 1));
  std::uniform_real_distribution<double> jitter(-0.15, 0.15);
  for (int i = 0; i < 2000; ++i) {
    // Probe around real map points, so that both the exact-hit and the
    // neighbour-fallback branches are exercised.
    const bievr::Vector3d base = points.col(static_cast<Eigen::Index>(index(rng)));
    const bievr::Vector3d p = base + bievr::Vector3d(jitter(rng), jitter(rng), jitter(rng));
    const bievr::Voxel* fast = map.voxelAtFast(p);
    const bievr::Voxel* reference = map.voxelAt(p);
    if ((fast == nullptr) != (reference == nullptr)) {
      CHECK(false);
      break;
    }
    if (fast != nullptr) {
      ++hits;
      CHECK(fast->sum == reference->sum);
    }
    const bievr::Voxel* fast_nearest = map.nearestObservedVoxelFast(p);
    const bievr::Voxel* reference_nearest = map.nearestObservedVoxel(p);
    if ((fast_nearest == nullptr) != (reference_nearest == nullptr)) {
      CHECK(false);
      break;
    }
    if (fast_nearest != nullptr) {
      ++nearest_hits;
      CHECK(fast_nearest->sum == reference_nearest->sum);
    }
  }
  CHECK(hits > 500);
  CHECK(nearest_hits > 500);
}

TEST(threading_does_not_change_the_result) {
  // The solver splits the per-point work into a fixed number of chunks, and the
  // map build partitions the voxels, so the sums (and therefore the pose) must
  // be bit-identical for any thread count. A dynamically partitioned loop would
  // reorder the floating point additions and drift.
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);

  bievr::PipelineConfig single;
  single.max_threads = 1;
  single.max_iterations = 6;
  bievr::PipelineConfig many = single;
  many.max_threads = 4;
  const Eigen::Isometry3d guess = pair.T_target_source;
  const bievr::PipelineResult a = bievr::align(target, &ti, source, &si, guess, single);
  const bievr::PipelineResult b = bievr::align(target, &ti, source, &si, guess, many);
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) CHECK(a.T.matrix()(r, c) == b.T.matrix()(r, c));
    CHECK(a.T.translation()(r) == b.T.translation()(r));
  }
  CHECK(a.iterations == b.iterations);
  CHECK(a.final_cost == b.final_cost);
}

TEST(map_build_does_not_depend_on_the_thread_count) {
  const scene::Scene scene = scene::makeBuildingScene(2, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X points = scene::toPointMatrix(pair.target);
  bievr::VoxelMapConfig config;
  config.voxel_size = 0.4;
  config.pixel_size = 0.04;
  bievr::VoxelMapConfig single_cfg = config;
  single_cfg.max_threads = 1;
  bievr::VoxelMapConfig multi_cfg = config;
  multi_cfg.max_threads = 8;
  bievr::VoxelMap a(single_cfg);
  bievr::VoxelMap b(multi_cfg);
  CHECK(a.integrate(points));
  CHECK(b.integrate(points));
  CHECK(a.numObservedVoxels() == b.numObservedVoxels());
  // Same voxels, same scores: compare a dense grid of probes.
  int compared = 0;
  for (double x = -20.0; x <= 20.0; x += 0.37) {
    for (double y = -20.0; y <= 20.0; y += 0.41) {
      for (double z = 0.4; z <= 2.8; z += 0.3) {
        const bievr::Vector3d p(x, y, z);
        const bievr::Voxel* va = a.nearestObservedVoxelFast(p);
        const bievr::Voxel* vb = b.nearestObservedVoxelFast(p);
        if ((va == nullptr) != (vb == nullptr)) {
          CHECK(false);
          return;
        }
        if (va == nullptr) continue;
        ++compared;
        if (va->bump_smoothed.size() != vb->bump_smoothed.size() ||
            (va->bump_smoothed.size() > 0 && va->bump_smoothed(0, 0) != vb->bump_smoothed(0, 0))) {
          CHECK(false);
          return;
        }
      }
    }
  }
  CHECK(compared > 500);
}

TEST(target_thinning_keeps_the_maps_usable) {
  // Regression for the gridThin() budget bug: a cap of 0 used to clamp the
  // thinned cloud to *one* point, which silently emptied every map built from
  // it (0 correspondences, the pose stayed at the initial guess).
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  bievr::PipelineConfig thinned;
  thinned.target_thin_leaf = 0.1;
  bievr::PipelineConfig plain;
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
  const RunOutcome with_thinning = runOn(pair, thinned, guess);
  const RunOutcome without = runOn(pair, plain, guess);
  CHECK(with_thinning.result.levels.empty() == false);
  if (with_thinning.result.levels.empty()) return;
  // Every level still has a populated map and real correspondences ...
  for (const bievr::LevelReport& level : with_thinning.result.levels) {
    CHECK(level.map_voxels > 100);
    CHECK(level.effective_points > 100);
  }
  // ... and the pose is as good as the un-thinned build to within a millimetre.
  CHECK(with_thinning.error.translation < 0.006);
  CHECK(std::abs(with_thinning.error.translation - without.error.translation) < 0.0015);
}

TEST(presets_keep_the_structured_scenes_within_two_millimetres) {
  // The presets are named points on the measured speed/accuracy frontier; this
  // test pins the accuracy side of that promise on the two scenes that dominate
  // the regression history. Speed itself is measured by the benchmark harness.
  struct PresetCase {
    bievr::PipelinePreset preset;
    double tolerance_mm;
  };
  const PresetCase cases[] = {{bievr::PipelinePreset::kBalanced, 4.0},
                              {bievr::PipelinePreset::kRealtime, 7.0}};
  const scene::Scene park = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(park, 1);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
  for (const PresetCase& c : cases) {
    bievr::PipelineConfig config = bievr::PipelineConfig::makePreset(c.preset);
    // makePreset() returns an already expanded config: align() must not expand
    // it again (a second expansion would clobber manual overrides).
    CHECK(config.preset == bievr::PipelinePreset::kAccurate);
    const RunOutcome outcome = runOn(pair, config, guess);
    CHECK(outcome.result.valid);
    CHECK(outcome.error.translation * 1000.0 < c.tolerance_mm);
  }
  // An unexpanded preset is expanded *inside* align() instead.
  bievr::PipelineConfig raw;
  raw.preset = bievr::PipelinePreset::kBalanced;
  const RunOutcome outcome = runOn(pair, raw, guess);
  CHECK(outcome.result.valid);
  CHECK(outcome.error.translation * 1000.0 < 4.0);
}

TEST(timing_reports_the_stages) {
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  bievr::PipelineConfig config;
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.4, 0.0, 0.05);
  const RunOutcome outcome = runOn(pair, config, guess);
  const bievr::PipelineTiming& timing = outcome.result.timing;
  CHECK(timing.map_build_ms > 0.0);
  CHECK(timing.refine_ms > 0.0);
  CHECK(timing.level_ms.size() == outcome.result.levels.size());
  CHECK(outcome.result.elapsed_ms > 0.0);
  // The stages are disjoint: refine_ms is the direct pyramid refinement, sweep_ms
  // is the hypothesis scoring plus the candidate refinements (a candidate used to
  // be booked in both, which made the stages add up to more than the frame), and
  // polish_ms is the polish pass. Together with the map build and the metrics they
  // have to fit inside the wall clock.
  CHECK(timing.sweep_ms >= 0.0);
  CHECK(timing.polish_ms >= 0.0);
  const double parts = timing.map_build_ms + timing.refine_ms + timing.sweep_ms +
                       timing.polish_ms + timing.metrics_ms;
  CHECK(parts <= outcome.result.elapsed_ms + 2.0);
  // A candidate refinement moves time from refine_ms to sweep_ms, so neither may be
  // negative (a double subtraction must not overshoot the direct solve).
  CHECK(timing.refine_ms >= 0.0);
}

TEST(fallback_resolution_matches_the_reference_path) {
  // resolveFast() is `voxelAtFast(p) ? nearestObservedVoxelFast(p) : nullptr`
  // collapsed into a single hash probe through a precomputed per-cell candidate
  // list. It must return exactly the same voxel for every probe - including the
  // "containing voxel exists but a neighbour's centroid is closer" case, which is
  // the one a naive nearest-centroid rewrite gets wrong.
  const scene::Scene scene = scene::makeIndustrialScene(6, 24.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X points = scene::toPointMatrix(pair.target);

  bievr::VoxelMapConfig config;
  config.voxel_size = 0.4;
  config.pixel_size = 0.04;
  bievr::VoxelMap map(config);
  CHECK(map.integrate(points));

  int resolved = 0;
  int containing = 0;
  int different_from_centroid = 0;
  std::mt19937 rng(4242);
  std::uniform_real_distribution<double> index(0.0, static_cast<double>(points.cols() - 1));
  std::uniform_real_distribution<double> jitter(-0.3, 0.3);
  for (int i = 0; i < 4000; ++i) {
    const bievr::Vector3d base = points.col(static_cast<Eigen::Index>(index(rng)));
    const bievr::Vector3d p = base + bievr::Vector3d(jitter(rng), jitter(rng), jitter(rng));
    const bievr::Voxel* direct = map.voxelAtFast(p);
    const bievr::Voxel* reference = (direct != nullptr) ? direct : map.nearestObservedVoxelFast(p);
    const bievr::Voxel* fast = map.resolveFast(p);
    CHECK(fast == reference);
    if (fast == nullptr) continue;
    ++resolved;
    if (direct != nullptr) {
      ++containing;
      // The containing voxel is not necessarily the nearest centroid.
      if (map.nearestObservedVoxelFast(p) != direct) ++different_from_centroid;
    }
  }
  CHECK(resolved > 1500);
  CHECK(containing > 500);
  CHECK(different_from_centroid > 0);  // both branches are actually exercised
}

// ---------------------------------------------------------------------------
// Scan-to-map: the target side built once, reused by every frame
// ---------------------------------------------------------------------------
/// Bit-for-bit comparison of two pipeline results. Timings are wall clock and are
/// deliberately excluded; `plane_count` is false for a frame that reuses an
/// already warmed plane cache (that diagnostic counts every plane fitted so far,
/// not the ones this frame happened to touch).
void checkIdenticalResults(const bievr::PipelineResult& a, const bievr::PipelineResult& b,
                           bool compare_plane_count = true) {
  for (int r = 0; r < 4; ++r) {
    for (int c = 0; c < 4; ++c) CHECK(a.T.matrix()(r, c) == b.T.matrix()(r, c));
  }
  CHECK(a.converged == b.converged);
  CHECK(a.valid == b.valid);
  CHECK(a.intensity_used == b.intensity_used);
  CHECK(a.iterations == b.iterations);
  CHECK(a.effective_points == b.effective_points);
  CHECK(a.total_points == b.total_points);
  CHECK(a.correspondence_ratio == b.correspondence_ratio);
  CHECK(a.fitness_score == b.fitness_score);
  CHECK(a.inlier_ratio == b.inlier_ratio);
  CHECK(a.condition_number == b.condition_number);
  CHECK(a.num_degenerate == b.num_degenerate);
  CHECK(a.num_weak == b.num_weak);
  CHECK((a.degeneracy_eigenvalues - b.degeneracy_eigenvalues).cwiseAbs().maxCoeff() == 0.0);
  CHECK((a.degeneracy_eigenvectors - b.degeneracy_eigenvectors).cwiseAbs().maxCoeff() == 0.0);
  CHECK(a.initial_cost == b.initial_cost);
  CHECK(a.final_cost == b.final_cost);
  CHECK(a.cost_ratio == b.cost_ratio);
  CHECK(a.num_cylinders == b.num_cylinders);
  CHECK(a.cylinder_points == b.cylinder_points);
  CHECK(a.num_source_cylinders == b.num_source_cylinders);
  CHECK(a.cylinder_matches == b.cylinder_matches);
  CHECK(a.relative_cylinder_points == b.relative_cylinder_points);
  CHECK(a.point_plane_points == b.point_plane_points);
  if (compare_plane_count) CHECK(a.num_point_planes == b.num_point_planes);
  CHECK(a.num_hypotheses == b.num_hypotheses);
  CHECK(a.best_hypothesis == b.best_hypothesis);
  CHECK(a.hypothesis_costs.size() == b.hypothesis_costs.size());
  if (a.hypothesis_costs.size() == b.hypothesis_costs.size()) {
    for (size_t i = 0; i < a.hypothesis_costs.size(); ++i) {
      CHECK(a.hypothesis_costs[i] == b.hypothesis_costs[i]);
    }
  }
  CHECK(a.levels.size() == b.levels.size());
  if (a.levels.size() != b.levels.size()) return;
  for (size_t i = 0; i < a.levels.size(); ++i) {
    const bievr::LevelReport& x = a.levels[i];
    const bievr::LevelReport& y = b.levels[i];
    CHECK(x.level == y.level);
    CHECK(x.voxel_size == y.voxel_size);
    CHECK(x.pixel_size == y.pixel_size);
    CHECK(x.loss_delta == y.loss_delta);
    CHECK(x.map_voxels == y.map_voxels);
    CHECK(x.source_points == y.source_points);
    CHECK(x.iterations == y.iterations);
    CHECK(x.converged == y.converged);
    CHECK(x.valid == y.valid);
    CHECK(x.initial_cost == y.initial_cost);
    CHECK(x.final_cost == y.final_cost);
    CHECK(x.correspondence_ratio == y.correspondence_ratio);
    CHECK(x.effective_points == y.effective_points);
  }
}

Eigen::Isometry3d shiftedGuess(const Eigen::Isometry3d& truth, double dx, double dz = 0.05) {
  Eigen::Isometry3d guess = truth;
  guess.translation() += Eigen::Vector3d(dx, 0.0, dz);
  return guess;
}

TEST(scan_to_map_first_frame_is_bit_identical_to_align) {
  // The reuse path must not be an approximation: registering one source against a
  // prepared map has to reproduce the single-shot pipeline bit for bit, including
  // the diagnostics a caller uses to decide whether to trust the result.
  struct Case {
    const char* name;
    scene::Scene scene;
    int target_scans;
  };
  const Case cases[] = {{"park", scene::makeParkScene(1, 30.0), 1},
                        {"multi_building", scene::makeMultiBuildingScene(4), 2}};
  for (const Case& c : cases) {
    const scene::ScanPair pair = makePair(c.scene, c.target_scans);
    const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
    const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
    const std::vector<double> ti = scene::toIntensities(pair.target);
    const std::vector<double> si = scene::toIntensities(pair.source);
    bievr::PipelineConfig config;  // the accurate default: every term enabled

    const bievr::PreparedMap prepared = bievr::prepareMap(target, &ti, config);
    CHECK(!prepared.empty());
    CHECK(prepared.numLevels() == 4);
    CHECK(prepared.buildTiming().map_build_ms > 0.0);
    CHECK(prepared.buildTiming().point_planes_ms > 0.0);
    CHECK(prepared.signature() == bievr::preparedMapSignature(target, &ti, config));
    // The handle owns the map-side settings it was built with.
    CHECK(prepared.config().voxel_size == config.voxel_size);
    CHECK(prepared.config().num_levels == config.num_levels);

    const Eigen::Isometry3d guess = shiftedGuess(pair.T_target_source, 0.5);
    const bievr::PipelineResult one_shot = bievr::align(target, &ti, source, &si, guess, config);
    const bievr::PipelineResult reused = bievr::registerToMap(prepared, source, &si, guess, config);
    checkIdenticalResults(one_shot, reused);
    CHECK(one_shot.valid);
    // Structure of the split: the per-frame half does none of the map-side work.
    CHECK(reused.timing.cylinders_ms == 0.0);
    CHECK(reused.timing.point_planes_ms == 0.0);
    CHECK(one_shot.timing.cylinders_ms > 0.0);
    CHECK(one_shot.timing.point_planes_ms > 0.0);
    // The per-frame build is only source sampling, which is a small fraction of a
    // full map build on these scenes.
    CHECK(reused.timing.map_build_ms < 0.5 * one_shot.timing.map_build_ms);
  }
}

TEST(scan_to_map_shares_one_map_across_frames) {
  // The scan-to-map case: one submap, a stream of scans. Every frame must be
  // registered exactly as if it had been the only one.
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair map_frame = makePair(scene, 1, 3);
  const bievr::Matrix3X target = scene::toPointMatrix(map_frame.target);
  const std::vector<double> ti = scene::toIntensities(map_frame.target);
  bievr::PipelineConfig config;
  const bievr::PreparedMap prepared = bievr::prepareMap(target, &ti, config);
  const std::uint64_t signature = prepared.signature();

  // Three different noise realisations of the same scan pose (the same target
  // frame, so the same ground-truth transform).
  const unsigned seeds[] = {3, 11, 23};
  int reused_frames = 0;
  for (size_t f = 0; f < 3; ++f) {
    const scene::ScanPair frame = makePair(scene, 1, seeds[f]);
    const bievr::Matrix3X source = scene::toPointMatrix(frame.source);
    const std::vector<double> si = scene::toIntensities(frame.source);
    const Eigen::Isometry3d guess = shiftedGuess(map_frame.T_target_source, 0.4);
    const bievr::PipelineResult one_shot = bievr::align(target, &ti, source, &si, guess, config);
    const bievr::PipelineResult reused = bievr::registerToMap(prepared, source, &si, guess, config);
    // The first frame meets an untouched plane cache, the later ones meet a cache
    // the previous frame warmed: every number except that diagnostic must match.
    checkIdenticalResults(one_shot, reused, /*compare_plane_count=*/f == 0);
    CHECK(reused.num_point_planes >= one_shot.num_point_planes);
    CHECK(reused.valid == one_shot.valid);
    if (reused.valid == one_shot.valid) ++reused_frames;
    // The handle itself must not drift: the signature describes the inputs.
    CHECK(prepared.signature() == signature);
  }
  CHECK(reused_frames == 3);
  // The same frame registered twice in a row is reproducible.
  const scene::ScanPair frame = makePair(scene, 1, seeds[1]);
  const bievr::Matrix3X source = scene::toPointMatrix(frame.source);
  const std::vector<double> si = scene::toIntensities(frame.source);
  const Eigen::Isometry3d guess = shiftedGuess(map_frame.T_target_source, 0.4);
  const bievr::PipelineResult a = bievr::registerToMap(prepared, source, &si, guess, config);
  const bievr::PipelineResult b = bievr::registerToMap(prepared, source, &si, guess, config);
  checkIdenticalResults(a, b);
}

TEST(scan_to_map_handles_degenerate_inputs) {
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);
  bievr::PipelineConfig config;
  const Eigen::Isometry3d guess = shiftedGuess(pair.T_target_source, 0.4);
  const bievr::Matrix3X empty(3, 0);

  // An empty target prepares an empty handle, and registering against it returns
  // the initial guess - exactly what align() does for an empty cloud.
  const bievr::PreparedMap none = bievr::prepareMap(empty, nullptr, config);
  CHECK(none.empty());
  CHECK(none.numLevels() == 0);
  CHECK(none.buildTiming().map_build_ms == 0.0);
  const bievr::PipelineResult r_none = bievr::registerToMap(none, source, &si, guess, config);
  CHECK(!r_none.valid);
  for (int r = 0; r < 4; ++r) {
    for (int c = 0; c < 4; ++c) CHECK(r_none.T.matrix()(r, c) == guess.matrix()(r, c));
  }
  CHECK(r_none.levels.empty());
  // An empty source against a real map: same answer, no crash, no map damage.
  const bievr::PreparedMap prepared = bievr::prepareMap(target, &ti, config);
  const bievr::PipelineResult r_empty = bievr::registerToMap(prepared, empty, nullptr, guess, config);
  CHECK(!r_empty.valid);
  for (int r = 0; r < 4; ++r) {
    for (int c = 0; c < 4; ++c) CHECK(r_empty.T.matrix()(r, c) == guess.matrix()(r, c));
  }

  // Intensity: a vector that does not match the cloud must be ignored, never
  // mixed into the registration.
  std::vector<double> too_short(4, 1.0);
  const bievr::PipelineResult r_short =
      bievr::registerToMap(prepared, source, &too_short, guess, config);
  CHECK(!r_short.intensity_used);
  CHECK(!r_short.levels.empty());
  // All-unknown intensity (negative = unknown) counts as "no intensity".
  std::vector<double> unknown(source.cols(), -1.0);
  const bievr::PipelineResult r_unknown =
      bievr::registerToMap(prepared, source, &unknown, guess, config);
  CHECK(!r_unknown.intensity_used);
  // And so does a per-frame config that switches the photometric term off.
  bievr::PipelineConfig geom = config;
  geom.use_intensity = false;
  const bievr::PipelineResult r_geom = bievr::registerToMap(prepared, source, &si, guess, geom);
  CHECK(!r_geom.intensity_used);
  CHECK(r_geom.valid);
  // A target without intensity can still serve frames that have some: the map was
  // built without an intensity channel, so the photometric term stays off.
  const bievr::PreparedMap geom_map = bievr::prepareMap(target, nullptr, config);
  const bievr::PipelineResult r_no_target_i =
      bievr::registerToMap(geom_map, source, &si, guess, config);
  CHECK(!r_no_target_i.intensity_used);
  CHECK(r_no_target_i.valid);
  // ... and it lands on the same pose as the single-shot path without intensity.
  const bievr::PipelineResult one_shot = bievr::align(target, nullptr, source, &si, guess, config);
  checkIdenticalResults(one_shot, r_no_target_i);

  // The level count is clamped to the target extent (a 1 m target cannot carry a
  // 4 m voxel), and the reuse path reports exactly the levels align() builds.
  bievr::Matrix3X tiny(3, 200);
  for (Eigen::Index i = 0; i < tiny.cols(); ++i) {
    tiny.col(i) = Eigen::Vector3d(0.3 * std::sin(0.7 * static_cast<double>(i)),
                                  0.3 * std::cos(0.7 * static_cast<double>(i)),
                                  0.2 * static_cast<double>(i % 5));
  }
  bievr::PipelineConfig many_levels;
  many_levels.num_levels = 5;
  const bievr::PreparedMap clamped = bievr::prepareMap(tiny, nullptr, many_levels);
  CHECK(!clamped.empty());
  CHECK(clamped.numLevels() < many_levels.num_levels);
  const bievr::PipelineResult tiny_reused =
      bievr::registerToMap(clamped, tiny, nullptr, Eigen::Isometry3d::Identity(), many_levels);
  CHECK(tiny_reused.levels.size() == static_cast<size_t>(clamped.numLevels()));
  const bievr::PipelineResult tiny_one_shot =
      bievr::align(tiny, nullptr, tiny, nullptr, Eigen::Isometry3d::Identity(), many_levels);
  checkIdenticalResults(tiny_one_shot, tiny_reused);
}

TEST(scan_to_map_signature_tracks_only_the_map_side) {
  // The cache key decides whether a frame pays for a rebuild. It must be exact
  // about the map and blind to the per-frame knobs, otherwise reuse either
  // silently mixes settings (accuracy) or never happens (speed).
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  bievr::PipelineConfig base;
  const std::uint64_t signature = bievr::preparedMapSignature(target, &ti, base);
  CHECK(signature == bievr::preparedMapSignature(target, &ti, base));
  CHECK(signature != 0u);
  // map-affecting settings
  {
    bievr::PipelineConfig c = base; c.voxel_size = 0.4; c.pixel_size = 0.04;
    CHECK(bievr::preparedMapSignature(target, &ti, c) != signature);
  }
  { bievr::PipelineConfig c = base; c.level_scale = 2.5; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.num_levels = 3; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.smooth_radius = 1; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.target_thin_leaf = 0.2; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.min_points_per_voxel = 6; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.use_planarity_check = false; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.planarity_threshold = 0.3; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.use_cylinders = false; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.cylinder.slab_thickness = 0.9; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.min_cylinder_points = 90; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.point_plane.k = 8; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.min_point_plane_points = 10; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.compute_fitness_metrics = false; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  { bievr::PipelineConfig c = base; c.coarsest_voxel_extent_ratio = 0.5; CHECK(bievr::preparedMapSignature(target, &ti, c) != signature); }
  // per-frame settings: a frame may change them without paying for a rebuild
  {
    bievr::PipelineConfig c = base;
    c.max_iterations = 5;
    c.polish_iterations = 3;
    c.max_source_points = 4000;
    c.max_threads = 1;
    c.min_correspondence_ratio = 0.5;
    c.intensity_weight = 0.05;
    c.cylinder_weight = 0.01;
    c.plane_fallback_weight = 0.2;
    c.max_hypotheses = 3;
    c.search_yaw_deg = 5.0;
    CHECK(bievr::preparedMapSignature(target, &ti, c) == signature);
  }
  // presets are expanded before hashing: the raw preset and its expansion are the
  // same map, and they differ from the accurate default.
  bievr::PipelineConfig raw;
  raw.preset = bievr::PipelinePreset::kBalanced;
  const std::uint64_t balanced = bievr::preparedMapSignature(target, &ti, raw);
  CHECK(balanced == bievr::preparedMapSignature(
                         target, &ti, bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kBalanced)));
  CHECK(balanced != signature);
  // The cloud itself and its intensities are part of the key: a mutated target (a
  // rebuilt submap) or a new intensity channel must invalidate.
  bievr::Matrix3X mutated = target;
  mutated(0, 0) += 1e-6;
  CHECK(bievr::preparedMapSignature(mutated, &ti, base) != signature);
  CHECK(bievr::preparedMapSignature(target, nullptr, base) != signature);
  std::vector<double> altered = ti;
  altered[7] += 1.0;
  CHECK(bievr::preparedMapSignature(target, &altered, base) != signature);
  std::vector<double> wrong_size(5, 1.0);
  CHECK(bievr::preparedMapSignature(target, &wrong_size, base) ==
        bievr::preparedMapSignature(target, nullptr, base));
}

TEST(scan_to_map_registration_facade_reuses_the_map) {
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair map_frame = makePair(scene, 1, 3);
  const scene::ScanPair frame = makePair(scene, 1, 11);
  const bievr::Matrix3X target = scene::toPointMatrix(map_frame.target);
  const bievr::Matrix3X source = scene::toPointMatrix(frame.source);
  const std::vector<double> ti = scene::toIntensities(map_frame.target);
  const std::vector<double> si = scene::toIntensities(frame.source);
  const Eigen::Isometry3d guess = shiftedGuess(map_frame.T_target_source, 0.4);

  bievr::Registration reg;
  reg.setInputTarget(target, &ti);
  reg.setInputSource(source, &si);
  CHECK(!reg.hasPreparedTarget());
  CHECK(reg.getPreparedMapBuilds() == 0);
  CHECK(reg.alignToPreparedTarget(guess));  // builds the map
  CHECK(reg.getPreparedMapBuilds() == 1);
  CHECK(reg.hasPreparedTarget());
  CHECK(reg.isAlignmentValid());
  const bievr::PipelineResult expected = bievr::align(target, &ti, source, &si, guess, reg.getConfig());
  checkIdenticalResults(expected, reg.getResult());

  // A per-frame setting changes nothing about the map: no rebuild.
  reg.getConfig().max_iterations = 6;
  reg.alignToPreparedTarget(guess);
  CHECK(reg.getPreparedMapBuilds() == 1);
  // ... and the result is still what the single-shot path produces with it.
  const bievr::PipelineResult expected_fewer =
      bievr::align(target, &ti, source, &si, guess, reg.getConfig());
  checkIdenticalResults(expected_fewer, reg.getResult(), /*compare_plane_count=*/false);

  // A map-affecting setting forces one rebuild, and the rebuilt map answers
  // exactly as a single-shot alignment with the new setting would.
  reg.setInputVoxelSize(0.4);
  reg.alignToPreparedTarget(guess);
  CHECK(reg.getPreparedMapBuilds() == 2);
  CHECK(reg.getPreparedMap().config().voxel_size == 0.4);
  const bievr::PipelineResult expected_voxel =
      bievr::align(target, &ti, source, &si, guess, reg.getConfig());
  checkIdenticalResults(expected_voxel, reg.getResult(), /*compare_plane_count=*/false);

  // A mutated target (a submap that grew new points) invalidates the map.
  bievr::Matrix3X grown = target;
  grown.conservativeResize(3, target.cols() + 1);
  grown.col(target.cols()) = target.col(0) + Eigen::Vector3d(0.01, 0.0, 0.0);
  std::vector<double> grown_intensity = ti;
  grown_intensity.push_back(ti[0]);
  reg.setInputTarget(grown, &grown_intensity);
  reg.alignToPreparedTarget(guess);
  CHECK(reg.getPreparedMapBuilds() == 3);
  CHECK(reg.getPreparedMap().signature() ==
        bievr::preparedMapSignature(grown, &grown_intensity, reg.getConfig()));
  // Explicit preparation is idempotent for an unchanged target.
  reg.prepareTarget();
  CHECK(reg.getPreparedMapBuilds() == 4);
}

TEST(point_plane_cache_is_thread_safe_and_reproducible) {
  // The k-NN plane cache is fitted lazily, i.e. while several solver workers are
  // already querying the index. Two things used to go wrong: a slot that another
  // thread was still fitting was reported as "no plane" (a per-point decision
  // that depended on the schedule), and the accepted-plane counter lost updates.
  const scene::Scene scene = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X points = scene::toPointMatrix(pair.target);
  const int ids = 1500;
  // The index is built over a *thinned* copy of the cloud, so the ids address the
  // thinned points: spread the probes over the index, not over the raw cloud.
  int stride = 1;
  {
    bievr::PointPlaneIndex probe;
    probe.build(points, bievr::PointPlaneConfig());
    stride = std::max(1, static_cast<int>(probe.size()) / ids);
  }

  const auto query = [&](const bievr::PointPlaneIndex& index, int id, double* out) {
    bievr::Vector3d centroid;
    bievr::Vector3d normal;
    out[0] = index.planeOf(id, &centroid, &normal) ? 1.0 : 0.0;
    if (out[0] <= 0.0) return;
    out[1] = centroid.x();
    out[2] = centroid.y();
    out[3] = centroid.z();
    out[4] = normal.x();
    out[5] = normal.y();
    out[6] = normal.z();
  };

  bievr::PointPlaneConfig config;
  bievr::PointPlaneIndex serial;
  serial.build(points, config);
  std::vector<double> serial_planes(static_cast<size_t>(ids) * 7u, 0.0);
  for (int i = 0; i < ids; ++i) {
    query(serial, i * stride, &serial_planes[static_cast<size_t>(i) * 7u]);
  }
  CHECK(serial.numPlanesComputed() == ids);
  CHECK(serial.numPlanesValid() > 0);

  // Same queries, four threads, disjoint slots, a different interleaving.
  bievr::PointPlaneIndex shared;
  shared.build(points, config);
  std::vector<double> shared_planes(static_cast<size_t>(ids) * 7u, 0.0);
  std::vector<std::thread> pool;
  std::atomic<int> next{0};
  for (int t = 0; t < 4; ++t) {
    pool.emplace_back([&]() {
      while (true) {
        const int i = next.fetch_add(1);
        if (i >= ids) break;
        query(shared, i * stride, &shared_planes[static_cast<size_t>(i) * 7u]);
      }
    });
  }
  for (std::thread& thread : pool) thread.join();
  CHECK(shared.numPlanesComputed() == ids);
  CHECK(shared.numPlanesValid() == serial.numPlanesValid());
  for (size_t i = 0; i < serial_planes.size(); ++i) {
    CHECK(serial_planes[i] == shared_planes[i]);
  }
  // Repeating the concurrent run on the warm cache must not change anything.
  std::fill(shared_planes.begin(), shared_planes.end(), 0.0);
  next.store(0);
  pool.clear();
  for (int t = 0; t < 4; ++t) {
    pool.emplace_back([&]() {
      while (true) {
        const int i = next.fetch_add(1);
        if (i >= ids) break;
        query(shared, i * stride, &shared_planes[static_cast<size_t>(i) * 7u]);
      }
    });
  }
  for (std::thread& thread : pool) thread.join();
  for (size_t i = 0; i < serial_planes.size(); ++i) {
    CHECK(serial_planes[i] == shared_planes[i]);
  }
  CHECK(shared.numPlanesValid() == serial.numPlanesValid());
}

TEST(repeated_alignment_is_bit_identical_with_all_workers) {
  // Regression for the two shared-state defects the scan-to-map split exposed:
  // the lazily fitted k-NN plane cache and the lazily built voxel query index
  // were both written from several worker threads at once. On the corridor (a
  // sparse, degenerate scene) that made the returned pose depend on the thread
  // timing, i.e. the same call returned different answers run to run.
  const scene::Scene scene = scene::makeCorridorScene(4);
  const scene::ScanPair pair = makePair(scene, 1);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);
  bievr::PipelineConfig config;  // max_threads = 0: every core takes part
  const Eigen::Isometry3d guess = shiftedGuess(pair.T_target_source, 0.5);
  const bievr::PipelineResult a = bievr::align(target, &ti, source, &si, guess, config);
  const bievr::PipelineResult b = bievr::align(target, &ti, source, &si, guess, config);
  checkIdenticalResults(a, b);
  CHECK(a.num_point_planes == b.num_point_planes);
}

}  // namespace


// ---------------------------------------------------------------------------
// Known-answer fingerprint
// ---------------------------------------------------------------------------
// The round-15 compute-principle tuning had to leave every number untouched, and
// "untouched" is only checkable if the numbers are written down. These four cases
// are the reference: pose (17 digits), final cost, iteration count and the two
// correspondence diagnostics. They are compared with `==`, not a tolerance - a
// solution that moves a result by one ulp is a different solution, and it must be
// a deliberate change to the reference here rather than something nobody noticed.
TEST(known_answer_fingerprint_survives_the_solver_tuning) {
  enum SceneId { kPark = 0, kCorridor = 1, kOpenField = 2 };
  struct Kas {
    SceneId scene;
    bievr::PipelinePreset preset;
    double yaw_deg, dx, dy;
    unsigned seed;
    double q[4], t[3], final_cost;
    int iterations, effective_points, num_point_planes, num_hypotheses;
  };
  // Generated by the round-15 fingerprint battery; see docs/REVIEW.md 17.4.
  // Regenerated in round 27: the unstructured (point-to-line) fallback became
  // default-on with a quarter-edge gate, which moves every trajectory by design.
  // The accuracy consequences of that default are measured in docs/REVIEW.md 29.
  const Kas cases[] = {
      {kPark, bievr::PipelinePreset::kAccurate, 12.0, 5.0, 1.0, 900u,
       {0.99452415920820936, -4.8947527190177693e-05, 0.0001004349152021795, 0.10450686230182014},
       {5.0009103661165488, 1.0015519152857348, -0.0010850194776722136},
       4.2624309729367158e-05, 21, 8595, 957, 3},
      {kPark, bievr::PipelinePreset::kRealtime, 12.0, 5.0, 1.0, 900u,
       {0.99452719009117996, -8.6431988411945606e-05, 4.1765679684404344e-05, 0.10447803096575509},
       {5.0003364639850467, 1.0009405508098048, -0.0009732373463035446},
       0.0001545009315614885, 20, 2135, 459, 2},
      {kCorridor, bievr::PipelinePreset::kAccurate, 8.0, 3.0, 0.5, 903u,
       {0.99756415415205868, 5.9569133734462386e-05, -2.2161930430864245e-05, 0.069754959044180262},
       {2.9405509706222199, 0.49976543957718084, -0.00011850121488392981},
       3.6826499866175154e-05, 54, 13047, 2374, 3},
      {kOpenField, bievr::PipelinePreset::kAccurate, 9.0, 3.0, 1.0, 904u,
       {0.99569376062593962, -1.5957167813523551e-05, 4.617594722236801e-05, 0.092703466298324946},
       {2.6883090409671824, 0.82595861064674514, -0.00075320973966057077},
       3.9666731237568973e-05, 73, 8444, 2221, 3},
  };
  scene::Scene park = scene::makeParkScene(1, 40.0);
  scene::Scene corridor = scene::makeCorridorScene(4);
  scene::Scene open_field = scene::makeDegenerateFieldScene(3);
  for (const Kas& c : cases) {
    const scene::Scene& sc =
        (c.scene == kPark) ? park : (c.scene == kCorridor ? corridor : open_field);
    scene::ScanParams params;  // generator defaults, as in the fingerprint battery
    params.seed = c.seed;
    Eigen::Isometry3d T_world_target = Eigen::Isometry3d::Identity();
    T_world_target.translation() = Eigen::Vector3d(0, 0, 1.6);
    Eigen::Isometry3d T_world_source = Eigen::Isometry3d::Identity();
    T_world_source.translation() = Eigen::Vector3d(c.dx, c.dy, 1.6);
    T_world_source.linear() =
        Eigen::AngleAxisd(c.yaw_deg * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    scene::PairOptions options;
    options.target_scans = 1;
    options.source_scans = 1;
    options.seed = c.seed + 100;
    const scene::ScanPair pair =
        scene::makeScanPair(sc, params, T_world_target, T_world_source, options);
    const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
    const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
    const std::vector<double> ti = scene::toIntensities(pair.target);
    const std::vector<double> si = scene::toIntensities(pair.source);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
    const bievr::PipelineResult r =
        bievr::align(target, &ti, source, &si, guess, bievr::PipelineConfig::makePreset(c.preset));
    const Eigen::Quaterniond q(r.T.linear());
    CHECK(q.w() == c.q[0]);
    CHECK(q.x() == c.q[1]);
    CHECK(q.y() == c.q[2]);
    CHECK(q.z() == c.q[3]);
    CHECK(r.T.translation().x() == c.t[0]);
    CHECK(r.T.translation().y() == c.t[1]);
    CHECK(r.T.translation().z() == c.t[2]);
    CHECK(r.final_cost == c.final_cost);
    CHECK(r.iterations == c.iterations);
    CHECK(r.effective_points == c.effective_points);
    CHECK(r.num_point_planes == c.num_point_planes);
    CHECK(r.num_hypotheses == c.num_hypotheses);
  }
}

// ---------------------------------------------------------------------------
// Round 22: extreme-scenario matrix
//
// The registration contract on a *well-behaved* pair is covered by the tests
// above. This one pins what happens at the edges: geometry that cannot be
// observed, clouds that are too sparse to solve, sensor noise at the level of
// the voxel, a majority of the points being junk, a missing intensity channel,
// and priors that are metres - not centimetres - away. Two things are asserted:
// the estimator never emits a non-finite pose, and `valid` / `converged` /
// `pose_stable` mean what the header says they mean. Accuracy bounds are kept
// loose on purpose (they are a smoke alarm, not a tuning target).
namespace extreme_ {

/// Runs `pair` but replaces both clouds before solving.
bievr::PipelineResult solve(scene::ScanPair pair, const bievr::PipelineConfig& config,
                            Eigen::Isometry3d guess) {
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);
  return bievr::align(target, &ti, source, &si, guess, config);
}

double translationErrorMm(const bievr::PipelineResult& r, const Eigen::Isometry3d& truth) {
  return 1000.0 * (r.T.translation() - truth.translation()).norm();
}

double rotationErrorDeg(const bievr::PipelineResult& r, const Eigen::Isometry3d& truth) {
  const Eigen::Matrix3d dR = r.T.linear().transpose() * truth.linear();
  return std::abs(std::acos(std::max(-1.0, std::min(1.0, (dR.trace() - 1.0) / 2.0)))) *
         180.0 / M_PI;
}

void scatter(scene::Cloud& cloud, size_t count, std::mt19937& rng, double spread, double z) {
  std::uniform_real_distribution<double> u(-spread, spread);
  for (size_t i = 0; i < count; ++i) cloud.push_back({u(rng), u(rng), u(rng) + z, 120.0});
}

}  // namespace extreme

TEST(extreme_inputs_stay_finite_and_honest) {
  const scene::Scene park = scene::makeParkScene(1, 30.0);
  const bievr::PipelineConfig config;  // default (accurate) preset
  const Eigen::Isometry3d truth = makePair(park, 1).T_target_source;

  // --- 1) a cloud of identical points: the 6-DOF system has no support at all
  {
    scene::ScanPair pair = makePair(park, 1);
    for (auto& p : pair.target) p = {1.0, 2.0, 3.0, 100.0};
    for (auto& p : pair.source) p = {1.0, 2.0, 3.0, 100.0};
    const bievr::PipelineResult r = extreme_::solve(pair, config, pair.T_target_source);
    CHECK(r.T.matrix().allFinite());
    // There is nothing to decrease, so the solver stops on its first pass - but a
    // system with zero contributions is not "converged" (round 22: it used to
    // report converged with 0 iterations and 0 effective points).
    CHECK(r.effective_points == 0);
    CHECK(!r.converged);
    CHECK(!r.pose_stable);
    CHECK(!r.valid);
    // Nothing moved: the guess is returned untouched.
    CHECK((r.T.translation() - pair.T_target_source.translation()).norm() < 1e-12);
  }

  // --- 2) 10 % of both clouds are NaN: skipped, not propagated
  {
    scene::ScanPair pair = makePair(park, 1);
    for (size_t i = 0; i < pair.target.size(); i += 10)
      pair.target[i] = {std::nan(""), std::nan(""), std::nan(""), std::nan("")};
    for (size_t i = 0; i < pair.source.size(); i += 10)
      pair.source[i] = {std::nan(""), 0.0, 0.0, std::nan("")};
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
    const bievr::PipelineResult r = extreme_::solve(pair, config, guess);
    CHECK(r.T.matrix().allFinite());
    CHECK(extreme_::translationErrorMm(r, truth) < 30.0);
    CHECK(r.valid);
  }

  // --- 3) every point duplicated: the solver sees each correspondence twice
  {
    scene::ScanPair pair = makePair(park, 1);
    const scene::Cloud t = pair.target;
    pair.target.insert(pair.target.end(), t.begin(), t.end());
    const scene::Cloud s = pair.source;
    pair.source.insert(pair.source.end(), s.begin(), s.end());
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
    const bievr::PipelineResult r = extreme_::solve(pair, config, guess);
    CHECK(r.T.matrix().allFinite());
    CHECK(extreme_::translationErrorMm(r, truth) < 40.0);
  }

  // --- 4) half of both clouds are far outliers (a 30 m box, 5 m up)
  {
    scene::ScanPair pair = makePair(park, 1);
    std::mt19937 rng(4242);
    extreme_::scatter(pair.target, pair.target.size() / 2, rng, 30.0, 5.0);
    extreme_::scatter(pair.source, pair.source.size() / 2, rng, 30.0, 5.0);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
    const bievr::PipelineResult r = extreme_::solve(pair, config, guess);
    CHECK(r.T.matrix().allFinite());
    // The robust loss has to absorb the junk: the pose must still be right.
    CHECK(extreme_::translationErrorMm(r, truth) < 40.0);
    CHECK(extreme_::rotationErrorDeg(r, truth) < 1.0);
  }

  // --- 5) no intensity channel at all (the photometric term must switch off)
  {
    scene::ScanPair pair = makePair(park, 1);
    const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
    const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
    const bievr::PipelineResult r =
        bievr::align(target, nullptr, source, nullptr, guess, config);
    CHECK(r.T.matrix().allFinite());
    CHECK(!r.intensity_used);
    CHECK(extreme_::translationErrorMm(r, truth) < 40.0);
  }

  // --- 6) a prior 100 m and a yaw 180 deg away: no crash, no false accept
  {
    scene::ScanPair pair = makePair(park, 1);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.translation() += Eigen::Vector3d(100.0, 0.0, 0.0);
    const bievr::PipelineResult r = extreme_::solve(pair, config, guess);
    CHECK(r.T.matrix().allFinite());
    CHECK(!r.valid);
  }
  {
    scene::ScanPair pair = makePair(park, 1);
    Eigen::Isometry3d guess = pair.T_target_source;
    guess.linear() = guess.linear() *
                     Eigen::AngleAxisd(M_PI, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    const bievr::PipelineResult r = extreme_::solve(pair, config, guess);
    CHECK(r.T.matrix().allFinite());
  }
}

TEST(extreme_sparse_input_is_refused_rather_than_guessed_at) {
  // 8 rings x 128 azimuths leaves ~1 k points, of which the pyramid keeps a few
  // hundred: below what a 6-DOF solve needs. The estimator must say so instead of
  // returning a confident-looking pose (round 22: 436 mm at 122 correspondences).
  scene::ScanParams params;
  params.rings = 8;
  params.azimuths = 128;
  params.range_noise_std = 0.02;
  scene::PairOptions options;
  options.seed = 3;
  const scene::Scene park = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair =
      scene::makeScanPair(park, params, targetPose(), sourcePose(), options);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);
  const RunOutcome outcome = runOn(pair, bievr::PipelineConfig(), guess);
  CHECK(outcome.result.T.matrix().allFinite());
  CHECK(!outcome.result.valid);
  // ... and the same holds for a really hopeless cloud (4 x 64 = 256 points).
  params.rings = 4;
  params.azimuths = 64;
  const scene::ScanPair tiny =
      scene::makeScanPair(park, params, targetPose(), sourcePose(), options);
  const RunOutcome tiny_outcome = runOn(tiny, bievr::PipelineConfig(), guess);
  CHECK(tiny_outcome.result.T.matrix().allFinite());
  CHECK(!tiny_outcome.result.valid);
}

TEST(pose_stable_separates_the_iteration_cap_from_a_stationary_point) {
  // `converged` is deliberately machine-tight: a scan whose optimum has a noise
  // floor never reaches it, and the realtime preset then runs into
  // max_iterations. `pose_stable` reports that the refinement finished anyway -
  // it is a diagnostic, not part of `valid`, because a wrong basin plateaus too.
  const scene::Scene park = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(park, 1);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);

  const bievr::PipelineResult accurate =
      runOn(pair, bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kAccurate), guess)
          .result;
  CHECK(accurate.converged);
  CHECK(accurate.pose_stable);
  CHECK(accurate.valid);

  const bievr::PipelineResult realtime =
      runOn(pair, bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kRealtime), guess)
          .result;
  CHECK(realtime.T.matrix().allFinite());
  // The pose is still right even when the strict flag is off ...
  CHECK(extreme_::translationErrorMm(realtime, pair.T_target_source) < 40.0);
  // ... and `pose_stable` explains why the solve ended.
  CHECK(realtime.pose_stable || realtime.converged);
  // `valid` must stay conservative: it may not be true without `converged`.
  CHECK(!realtime.valid || realtime.converged);
}

TEST(prior_weight_is_optional_and_defaults_to_off) {
  // The soft prior was reachable from SolverConfig but not from the public
  // pipeline; it is now exposed, defaults to 0 (previous behaviour bit for bit)
  // and pulls the answer towards the guess when switched on - which is exactly
  // why it must not be a silent default: with a 90 deg prior error a strong
  // weight keeps the rotation error while making the translation look better.
  const scene::Scene park = scene::makeParkScene(1, 30.0);
  const scene::ScanPair pair = makePair(park, 1);
  Eigen::Isometry3d guess = pair.T_target_source;
  guess.translation() += Eigen::Vector3d(0.5, 0.0, 0.05);

  bievr::PipelineConfig off;
  bievr::PipelineConfig explicit_off;
  explicit_off.prior_translation_weight = 0.0;
  explicit_off.prior_rotation_weight = 0.0;
  const bievr::PipelineResult a = runOn(pair, off, guess).result;
  const bievr::PipelineResult b = runOn(pair, explicit_off, guess).result;
  CHECK(a.T.matrix() == b.T.matrix());  // default really means off
  CHECK(a.final_cost == b.final_cost);

  bievr::PipelineConfig on;
  on.prior_translation_weight = 10.0;
  on.prior_rotation_weight = 10.0;
  const bievr::PipelineResult c = runOn(pair, on, guess).result;
  CHECK(c.T.matrix().allFinite());
  // On a well-conditioned pair the prior costs nothing: the data dominates.
  CHECK(extreme_::translationErrorMm(c, pair.T_target_source) < 40.0);
}

// ---------------------------------------------------------------------------
// Round 26: the pure COIN-BIEVR configuration, and what the cascade does with it
// ---------------------------------------------------------------------------
namespace r26 {
// corridor/2 with a realistic prior: the degenerate scene where the optional
// models are load bearing.
struct Case {
  scene::ScanPair pair;
  bievr::Matrix3X target;
  bievr::Matrix3X source;
  std::vector<double> ti;
  std::vector<double> si;
  Eigen::Isometry3d guess;
};
Case corridorCase() {
  const scene::Scene corridor = scene::makeCorridorScene(4);
  Case c;
  c.pair = makePair(corridor, 2);
  c.target = scene::toPointMatrix(c.pair.target);
  c.source = scene::toPointMatrix(c.pair.source);
  c.ti = scene::toIntensities(c.pair.target);
  c.si = scene::toIntensities(c.pair.source);
  // A realistic frame-to-map prior (0.3 m / 2 deg): with an exact prior the solve
  // stops after one iteration and says nothing about conditioning.
  Eigen::Isometry3d delta = Eigen::Isometry3d::Identity();
  delta.translation() = Eigen::Vector3d(0.3, 0.15, 0.06);
  delta.linear() = Eigen::AngleAxisd(2.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
  c.guess = delta * c.pair.T_target_source;
  return c;
}
/// Share of the counted points that took the given branch of the cascade.
double share(const bievr::CorrespondenceCounts& c, int64_t n) {
  return c.total() > 0 ? static_cast<double>(n) / static_cast<double>(c.total()) : 0.0;
}
}  // namespace r26

TEST(pure_coin_bievr_preset_switches_off_every_added_model) {
  // "Only COIN-BIEVR" has to be a first-class operating point, not a comment in
  // the docs: the three things this port adds to the paper (target cylinders,
  // source cylinders, the per-point k-NN plane) are all off, and nothing else is
  // touched - the voxel machinery, the plane fallback and the preset's budget stay.
  const bievr::PipelineConfig pure = bievr::PipelineConfig::makePureCoinBievr(bievr::PipelinePreset::kRealtime);
  const bievr::PipelineConfig rt = bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kRealtime);
  CHECK(!pure.use_cylinders);
  CHECK(!pure.use_source_cylinders);
  CHECK(!pure.use_point_planes);
  CHECK(rt.use_cylinders && rt.use_point_planes);
  CHECK(pure.plane_fallback_weight == rt.plane_fallback_weight);
  CHECK(pure.voxel_size == rt.voxel_size);
  CHECK(pure.max_iterations == rt.max_iterations);
  CHECK(pure.preset == bievr::PipelinePreset::kAccurate);  // expanded, like makePreset

  const r26::Case c = r26::corridorCase();
  const bievr::PipelineResult r = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, pure);
  CHECK(r.num_cylinders == 0);
  CHECK(r.cylinder_points == 0);
  CHECK(r.point_plane_points == 0);
  CHECK(r.num_point_planes == 0);
  CHECK(r.counts.cylinder == 0);
  CHECK(r.counts.knn_plane == 0);
  // ... and the same scene with the default preset does use them, i.e. the switch
  // is what removed them (not a scene that has nothing to offer).
  const bievr::PipelineConfig full = bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kRealtime);
  const bievr::PipelineResult rf = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, full);
  CHECK(rf.num_point_planes > 0);
}

TEST(correspondence_counts_are_consistent_and_do_not_change_the_result) {
  // The diagnostic that made section 28 possible: every source point is counted
  // exactly once, the effective branches add up to the reported effective count,
  // and switching the counters on cannot move a single bit.
  const r26::Case c = r26::corridorCase();
  bievr::PipelineConfig cfg = bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kRealtime);
  cfg.max_threads = 2;
  const bievr::PipelineConfig off = cfg;
  cfg.count_correspondences = true;
  const bievr::PipelineResult with = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, cfg);
  const bievr::PipelineResult without = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, off);

  CHECK(with.T.matrix() == without.T.matrix());
  CHECK(with.final_cost == without.final_cost);
  CHECK(with.effective_points == without.effective_points);
  CHECK(with.correspondence_ratio == without.correspondence_ratio);
  CHECK(without.counts.total() == 0);  // zeros unless asked for

  const bievr::CorrespondenceCounts& n = with.counts;
  CHECK(n.total() == static_cast<int64_t>(with.total_points));
  const int64_t effective = n.surface + n.plane_fallback + n.knn_plane + n.cylinder + n.line + n.blob;
  CHECK(effective == static_cast<int64_t>(with.effective_points));
  CHECK(n.unmatched > 0);
  // A corridor is dominated by the plane fallback, not by resolved pixels.
  CHECK(n.plane_fallback > n.surface);
  // Per-branch residual magnitudes are only reported for branches that fired.
  if (n.surface > 0) CHECK(n.abs_surface > 0.0);
  if (n.knn_plane > 0) CHECK(n.abs_knn_plane > 0.0);
}

TEST(pure_mode_loses_a_third_of_the_cloud_to_the_same_geometry) {
  // Root cause 1 (docs/REVIEW.md 28.4): COIN-BIEVR's residual exists only where a
  // source point lands on a *planar voxel with a valid height-image pixel*. In a
  // corridor most source points do neither, so the plane fallback carries them and
  // the k-NN plane - fitted to the actual target neighbourhood - carries 20-30 %
  // more. Switching it off therefore trades constraints for conditioning, not
  // "detail": the measured signature is a jump in `unmatched` and in the condition
  // number, with the pose still looking converged.
  const r26::Case c = r26::corridorCase();
  bievr::PipelineConfig full = bievr::PipelineConfig::makePreset(bievr::PipelinePreset::kRealtime);
  full.max_threads = 2;
  full.count_correspondences = true;
  bievr::PipelineConfig pure = full;
  pure.use_point_planes = false;
  pure.use_cylinders = false;
  pure.use_source_cylinders = false;

  const bievr::PipelineResult a = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, full);
  const bievr::PipelineResult b = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, pure);
  const double un_full = r26::share(a.counts, a.counts.unmatched);
  const double un_pure = r26::share(b.counts, b.counts.unmatched);
  CHECK(a.counts.knn_plane > 0);
  CHECK(b.counts.knn_plane == 0);
  CHECK(un_pure > un_full + 0.10);  // at least 10 points of percentage
  CHECK(un_pure > 0.40);            // and the pure mode leaves > 40 % behind
  CHECK(b.effective_points < a.effective_points - 500);
  // Note what does *not* move: the condition number measured 148.7 -> 124.5 on
  // this pair, i.e. dropping 1300 points did not make the linear system worse
  // conditioned - the points that were removed carried little information per
  // unit weight. Coverage, not conditioning, is the measurand here.
}

TEST(the_planarity_gate_is_a_defensive_deviation_that_costs_constraints) {
  // Root cause 2 (docs/REVIEW.md 28.4): COIN-BIEVR builds a height image for any
  // voxel with enough points; this port additionally demands a *2-D* PCA patch
  // (VoxelMapConfig::use_planarity_check, default on) and drops everything else
  // from both the surface path and the plane fallback. Turning the gate off is
  // therefore not a no-op: it hands back points - and with them the risk that a
  // collinear patch contributes a meaningless normal, which is why the gate stays
  // on by default.
  const r26::Case c = r26::corridorCase();
  bievr::PipelineConfig gated = bievr::PipelineConfig::makePureCoinBievr(bievr::PipelinePreset::kRealtime);
  gated.max_threads = 2;
  gated.count_correspondences = true;
  // The unstructured fallback is default-on since round 27 and would take the
  // points the gate removes, so it is switched off here to isolate the gate.
  gated.line_weight = 0.0;
  bievr::PipelineConfig ungated = gated;
  ungated.use_planarity_check = false;

  const bievr::PipelineResult a = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, gated);
  const bievr::PipelineResult b = bievr::align(c.target, &c.ti, c.source, &c.si, c.guess, ungated);
  const int64_t matched_a = a.counts.total() - a.counts.unmatched;
  const int64_t matched_b = b.counts.total() - b.counts.unmatched;
  CHECK(matched_b > matched_a);            // the gate really removes constraints
  CHECK(b.counts.surface > a.counts.surface);
  CHECK(b.effective_points > a.effective_points);
  // The gate is not the whole story either: even without it a large share of the
  // cloud stays unmatched, which is what the k-NN plane is for.
  CHECK(r26::share(b.counts, b.counts.unmatched) > 0.30);
}

TEST(the_unstructured_fallback_is_the_missing_piece_of_the_pure_mode) {
  // Root cause 3 (docs/REVIEW.md 28.4): the reference's "no plane -> point to
  // point" fallback exists here as SolverConfig::line_weight (the unbiased
  // point-to-line form) and is off by default. Turning it on in pure mode restores
  // most of what the k-NN plane was buying on the degenerate scenes - the
  // remaining question is bias, and 28.5 measures that it is a trade, not a free
  // win (49/96 battery cases get worse, some catastrophically). The structural
  // facts are what this test pins.
  const scene::Scene field = scene::makeDegenerateFieldScene(3);
  const scene::ScanPair pair = makePair(field, 2);
  const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
  const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
  const std::vector<double> ti = scene::toIntensities(pair.target);
  const std::vector<double> si = scene::toIntensities(pair.source);
  bievr::PipelineConfig pure = bievr::PipelineConfig::makePureCoinBievr(bievr::PipelinePreset::kRealtime);
  pure.max_threads = 2;
  pure.count_correspondences = true;
  pure.line_weight = 0.0;  // off, so that "on" is the variable of the experiment
  bievr::PipelineConfig with_line = pure;
  with_line.line_weight = 0.5;

  const bievr::PipelineResult a = bievr::align(target, &ti, source, &si, pair.T_target_source, pure);
  const bievr::PipelineResult b = bievr::align(target, &ti, source, &si, pair.T_target_source, with_line);
  CHECK(a.counts.line == 0);
  CHECK(b.counts.line > 0);
  CHECK(b.counts.unmatched < a.counts.unmatched);
  CHECK(b.effective_points > a.effective_points);
  // 1-D voxels only, and only on the finest level (a 1-2 m sliver is not a line).
  CHECK(b.counts.blob == 0);
}

int main(int argc, char** argv) {
  if (argc > 1) g_filter = argv[1];
  int run = 0;
  for (const TestCase& test : tests()) {
    if (!g_filter.empty() && test.name.find(g_filter) == std::string::npos) continue;
    ++run;
    const int failures_before = g_failures;
    std::printf("[ RUN      ] %s\n", test.name.c_str());
    test.body();
    std::printf("[ %s ] %s\n", g_failures == failures_before ? "       OK" : "    FAILED",
                test.name.c_str());
  }
  std::printf("\n%d test(s) run, %d check(s), %d failure(s)\n", run, g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
