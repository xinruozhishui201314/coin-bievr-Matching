// SPDX-License-Identifier: BSD-3-Clause
//
// Accuracy / robustness benchmark used to produce the tables in
// docs/REVIEW.md. Everything runs on the analytic scenes of
// test/scenes/scene_generator.h, i.e. without any data set to download.
//
//   ./benchmark            full run (a few minutes)
//   ./benchmark --quick    one trial per configuration
//
// The output is Markdown so that it can be pasted into the documentation.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Geometry>

#include "pcl_bievr/bievr_api.h"
#include "scenes/scan_pair.h"
#include "scenes/scene_generator.h"

namespace {

struct SceneEntry {
  std::string name;
  scene::Scene scene;
};

struct Stats {
  int successes = 0;
  int trials = 0;
  double mean_translation = 0.0;
  double max_translation = 0.0;
  double mean_rotation = 0.0;
  double mean_time_ms = 0.0;
  double mean_correspondence = 0.0;
  double mean_cost = 0.0;
  double mean_weak = 0.0;
};

Stats runCase(const scene::Scene& scene, int target_scans, bool use_intensity, double offset,
              double yaw_deg, int trials, unsigned seed_base) {
  scene::ScanParams params;
  params.rings = 128;
  params.azimuths = 1024;
  params.range_noise_std = 0.02;

  Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
  world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
  Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
  world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
  world_source.linear() =
      Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();

  Stats stats;
  stats.trials = trials;
  double sum_translation = 0.0;
  double sum_rotation = 0.0;
  double sum_time = 0.0;
  double sum_correlation = 0.0;
  double sum_cost = 0.0;
  double sum_weak = 0.0;
  for (int trial = 0; trial < trials; ++trial) {
    std::mt19937 rng(seed_base + 7919u * static_cast<unsigned>(trial));
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    scene::PairOptions options;
    options.target_scans = target_scans;
    options.seed = seed_base + static_cast<unsigned>(trial);
    const scene::ScanPair pair =
        scene::makeScanPair(scene, params, world_target, world_source, options);

    Eigen::Isometry3d guess = pair.T_target_source;
    if (offset > 0.0) {
      Eigen::Vector3d direction(uniform(rng), uniform(rng), 0.3 * uniform(rng));
      if (direction.norm() > 1e-9) direction.normalize();
      guess.translation() += offset * direction;
    }
    if (yaw_deg > 0.0) {
      Eigen::Vector3d axis(uniform(rng), uniform(rng), 0.2 * uniform(rng));
      if (axis.norm() > 1e-9) axis.normalize();
      guess.linear() *= Eigen::AngleAxisd(yaw_deg * M_PI / 180.0 * uniform(rng), axis)
                            .toRotationMatrix();
    }

    const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
    const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
    const std::vector<double> target_intensity = scene::toIntensities(pair.target);
    const std::vector<double> source_intensity = scene::toIntensities(pair.source);

    bievr::PipelineConfig config;
    config.use_intensity = use_intensity;
    const bievr::PipelineResult result = bievr::align(
        target, &target_intensity, source, &source_intensity, guess, config);

    double translation = 0.0;
    double rotation = 0.0;
    scene::poseError(result.T, pair.T_target_source, translation, rotation);
    const bool success = result.valid && translation < 0.1 && rotation < 0.5;
    stats.successes += success ? 1 : 0;
    sum_translation += translation;
    sum_rotation += rotation;
    sum_time += result.elapsed_ms;
    sum_correlation += result.correspondence_ratio;
    sum_cost += result.final_cost;
    sum_weak += result.num_weak;
    stats.max_translation = std::max(stats.max_translation, translation);
  }
  const double n = static_cast<double>(std::max(1, trials));
  stats.mean_translation = sum_translation / n;
  stats.mean_rotation = sum_rotation / n;
  stats.mean_time_ms = sum_time / n;
  stats.mean_correspondence = sum_correlation / n;
  stats.mean_cost = sum_cost / n;
  stats.mean_weak = sum_weak / n;
  return stats;
}

void printRow(const std::string& scene, int target_scans, bool use_intensity, double offset,
              double yaw, const Stats& s) {
  std::printf("| %s | %d | %s | %.1f m / %.0f deg | %d/%d | %.1f | %.1f | %.2f | %.4f | %.1f | %.0f |\n",
              scene.c_str(), target_scans, use_intensity ? "yes" : "no", offset, yaw,
              s.successes, s.trials, s.mean_translation * 1000.0, s.max_translation * 1000.0,
              s.mean_correspondence, s.mean_cost, s.mean_weak, s.mean_time_ms);
}

}  // namespace

int main(int argc, char** argv) {
  int trials = 5;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--quick") == 0) trials = 1;
  }

  std::vector<SceneEntry> scenes;
  scenes.push_back({"park (40 m, 14 trees, benches)", scene::makeParkScene(1, 40.0)});
  scenes.push_back({"building (50 m block, 4 floors)", scene::makeBuildingScene(2, 50.0)});
  scenes.push_back({"corridor (80 m, 4x2.5 m)", scene::makeCorridorScene(4)});
  scenes.push_back({"open field (2 poles)", scene::makeDegenerateFieldScene(3)});

  std::printf("# BIEVR registration benchmark\n\n");
  std::printf("Trials per configuration: %d. Success = valid alignment, translation error "
              "< 100 mm and rotation error < 0.5 deg.\n\n", trials);

  std::printf("## Initialisation basin (perturbed initial guess)\n\n");
  std::printf("| scene | scans | intensity | perturbation | success | mean te [mm] | max te [mm] "
              "| corr. ratio | mean cost | weak | time [ms] |\n");
  std::printf("|---|---|---|---|---|---|---|---|---|---|---|\n");
  const double offsets[] = {0.0, 0.2, 0.5, 1.0, 2.0};
  const double yaws[] = {0.0, 2.0, 5.0, 10.0, 20.0};
  for (const SceneEntry& entry : scenes) {
    for (int target_scans : {1, 5}) {
      for (bool use_intensity : {false, true}) {
        for (int level = 0; level < 5; ++level) {
          const Stats s = runCase(entry.scene, target_scans, use_intensity, offsets[level],
                                  yaws[level], trials, 1000u + static_cast<unsigned>(level));
          printRow(entry.name, target_scans, use_intensity, offsets[level], yaws[level], s);
        }
      }
    }
  }

  // ---------------------------------------------------------------- search mode
  std::printf("\n## Loop-closure mode (hypothesis search, prior only 3 m / 15 deg)\n\n");
  std::printf("| scene | scans | intensity | success | mean te [mm] | mean re [deg] | "
              "hypotheses | time [ms] |\n");
  std::printf("|---|---|---|---|---|---|---|---|\n");
  for (const SceneEntry& entry : scenes) {
    for (bool use_intensity : {false, true}) {
      int successes = 0;
      double sum_translation = 0.0;
      double sum_rotation = 0.0;
      double sum_time = 0.0;
      int hypotheses = 0;
      const int search_trials = std::max(1, trials / 2);
      for (int trial = 0; trial < search_trials; ++trial) {
        scene::ScanParams params;
        params.rings = 128;
        params.azimuths = 1024;
        params.range_noise_std = 0.02;
        Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
        world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
        Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
        world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
        world_source.linear() =
            Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
        scene::PairOptions options;
        options.target_scans = 5;
        options.seed = 77u + static_cast<unsigned>(trial);
        const scene::ScanPair pair =
            scene::makeScanPair(entry.scene, params, world_target, world_source, options);

        Eigen::Isometry3d guess = pair.T_target_source;
        guess.translation() += Eigen::Vector3d(2.0, -1.5, 0.0);
        guess.linear() *= Eigen::AngleAxisd(15.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ())
                              .toRotationMatrix();

        const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
        const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
        const std::vector<double> target_intensity = scene::toIntensities(pair.target);
        const std::vector<double> source_intensity = scene::toIntensities(pair.source);
        bievr::PipelineConfig config;
        config.use_intensity = use_intensity;
        config.search_initial_guess = true;
        config.search_translation = 4.0;
        config.search_translation_steps = 3;
        config.search_yaw_deg = 20.0;
        config.search_yaw_steps = 9;
        config.max_hypotheses = 2;
        const bievr::PipelineResult result = bievr::align(
            target, &target_intensity, source, &source_intensity, guess, config);
        double translation = 0.0;
        double rotation = 0.0;
        scene::poseError(result.T, pair.T_target_source, translation, rotation);
        successes += (result.valid && translation < 0.1 && rotation < 0.5) ? 1 : 0;
        sum_translation += translation;
        sum_rotation += rotation;
        sum_time += result.elapsed_ms;
        hypotheses += result.num_hypotheses;
      }
      const double n = static_cast<double>(search_trials);
      std::printf("| %s | 5 | %s | %d/%d | %.1f | %.2f | %.0f | %.0f |\n", entry.name.c_str(),
                  use_intensity ? "yes" : "no", successes, search_trials,
                  sum_translation / n * 1000.0, sum_rotation / n, hypotheses / n, sum_time / n);
    }
  }

  // --------------------------------------------------------------- noise sweep
  std::printf("\n## Range noise robustness (5-scan submap, initial error 0.5 m / 5 deg)\n\n");
  std::printf("| scene | intensity | range noise [m] | success | mean te [mm] | mean corr. "
              "ratio |\n");
  std::printf("|---|---|---|---|---|---|\n");
  for (const SceneEntry& entry : scenes) {
    for (bool use_intensity : {false, true}) {
      for (double noise : {0.01, 0.02, 0.05}) {
        scene::ScanParams params;
        params.rings = 128;
        params.azimuths = 1024;
        params.range_noise_std = noise;
        Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
        world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
        Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
        world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
        world_source.linear() =
            Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
        scene::PairOptions options;
        options.target_scans = 5;
        options.seed = 123;
        options.target_range_noise = noise;
        options.source_range_noise = noise;
        const scene::ScanPair pair =
            scene::makeScanPair(entry.scene, params, world_target, world_source, options);
        const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
        const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
        const std::vector<double> target_intensity = scene::toIntensities(pair.target);
        const std::vector<double> source_intensity = scene::toIntensities(pair.source);
        Eigen::Isometry3d guess = pair.T_target_source;
        guess.translation() += Eigen::Vector3d(0.4, 0.3, 0.05);
        guess.linear() *= Eigen::AngleAxisd(5.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ())
                              .toRotationMatrix();
        bievr::PipelineConfig config;
        config.use_intensity = use_intensity;
        const bievr::PipelineResult result = bievr::align(
            target, &target_intensity, source, &source_intensity, guess, config);
        double translation = 0.0;
        double rotation = 0.0;
        scene::poseError(result.T, pair.T_target_source, translation, rotation);
        const bool success = result.valid && translation < 0.1 && rotation < 0.5;
        std::printf("| %s | %s | %.2f | %s | %.1f | %.2f |\n", entry.name.c_str(),
                    use_intensity ? "yes" : "no", noise, success ? "yes" : "no",
                    translation * 1000.0, result.correspondence_ratio);
      }
    }
  }

  // ------------------------------------------------------------------ degeneracy
  std::printf("\n## Degeneracy analysis at the ground-truth pose\n\n");
  std::printf("| scene | scans | min scaled eigenvalue | weak directions | condition number |\n");
  std::printf("|---|---|---|---|---|\n");
  for (const SceneEntry& entry : scenes) {
    scene::ScanParams params;
    params.rings = 128;
    params.azimuths = 1024;
    params.range_noise_std = 0.02;
    Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
    world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
    Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
    world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
    world_source.linear() =
        Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    for (int target_scans : {1, 5}) {
      scene::PairOptions options;
      options.target_scans = target_scans;
      options.seed = 11;
      const scene::ScanPair pair =
          scene::makeScanPair(entry.scene, params, world_target, world_source, options);
      const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
      const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
      bievr::PipelineConfig config;
      config.use_intensity = false;
      const bievr::PipelineResult result =
          bievr::align(target, nullptr, source, nullptr, pair.T_target_source, config);
      std::printf("| %s | %d | %.2e | %d | %.0f |\n", entry.name.c_str(), target_scans,
                  result.degeneracy_eigenvalues(0), result.num_weak, result.condition_number);
    }
  }
  return 0;
}
