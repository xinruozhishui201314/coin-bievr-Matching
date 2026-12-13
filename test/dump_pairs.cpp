// SPDX-License-Identifier: BSD-3-Clause
//
// Dumps the synthetic registration cases used by the reference comparison
// (`test/bench_vs_reference.py`) to disk, and runs BIEVR on them.
//
// The point of the dump is that every method sees *bit identical* inputs: the
// same target/source clouds, the same ground truth and the same initial guesses.
// The Python side then runs small_gicp (GICP / point-to-plane ICP) and KISS-ICP
// on those files, so the comparison does not depend on two independent scene
// re-implementations.
//
// Usage: dump_pairs <output-directory>
//
// Binary layout (little endian, float64 unless noted):
//   int32 nT, int32 nM, int32 n_init
//   f64 target(3*nT), f64 source(3*nM)
//   f64 T_gt(16), f64 init(n_init*16)
//   f64 intensity_target(nT), f64 intensity_source(nM)
//   f64 bevr_T(n_init*16), f64 bevr_te(n_init), f64 bevr_re(n_init),
//   f64 bevr_corr(n_init), f64 bevr_time_ms(n_init), int32 bevr_valid(n_init)

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "pcl_bievr/bievr_pipeline.h"
#include "scenes/scan_pair.h"

namespace {

struct Init {
  const char* name;
  double offset_m;
  double yaw_deg;
};

// A negative offset means "identity" - a true cold start. It used to be encoded
// as offset 0, which silently produced the *exact* pose as the initial guess:
// every "no prior" row of the previous comparison was in fact a perfect prior
// for BIEVR/GICP/ICP while KISS-ICP (which ignores the guess) really was cold.
const Init kInits[] = {{"prior_0.5m_5deg", 0.5, 5.0},
                       {"prior_1.0m_10deg", 1.0, 10.0},
                       {"no_prior", -1.0, 0.0}};

void writeVec(std::ofstream& out, const std::vector<double>& v) {
  out.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(double)));
}

void writeMatrix4(std::ofstream& out, const Eigen::Matrix4d& m) {
  std::vector<double> v(16);
  for (int r = 0; r < 4; ++r) {
    for (int c = 0; c < 4; ++c) v[static_cast<size_t>(r * 4 + c)] = m(r, c);
  }
  writeVec(out, v);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string out_dir = (argc > 1) ? argv[1] : "/tmp/bench_pairs";
  std::filesystem::create_directories(out_dir);

  struct SceneEntry {
    const char* id;
    scene::Scene scene;
  };

  std::vector<SceneEntry> scenes;
  scenes.push_back({"park", scene::makeParkScene(1, 40.0)});
  scenes.push_back({"street", scene::makeBuildingScene(2, 50.0)});
  scenes.push_back({"multibuilding", scene::makeMultiBuildingScene(4, 26.0)});
  scenes.push_back({"corridor", scene::makeCorridorScene(5)});
  scenes.push_back({"industrial", scene::makeIndustrialScene(6, 45.0)});
  scenes.push_back({"grove", scene::makeGroveScene(7, 40.0)});
  scenes.push_back({"openfield", scene::makeDegenerateFieldScene(3)});

  const int trials = 4;
  // Optional scene filter (`DUMP_SCENES=park,grove`), for splitting a long dump
  // across machines/cores. The numeric prefix of every case file is derived from
  // the scene's position in the full list, so a filtered run produces exactly the
  // same file names as an unfiltered one.
  const char* only = std::getenv("DUMP_SCENES");
  const auto wanted = [&](const char* id) {
    if (only == nullptr) return true;
    const std::string all(only);
    const std::string key(id);
    size_t pos = 0;
    while ((pos = all.find(key, pos)) != std::string::npos) {
      const bool left = (pos == 0) || (all[pos - 1] == ',');
      const bool right = (pos + key.size() == all.size()) || (all[pos + key.size()] == ',');
      if (left && right) return true;
      pos += key.size();
    }
    return false;
  };
  int scene_position = -1;
  for (const SceneEntry& entry : scenes) {
    ++scene_position;
    if (!wanted(entry.id)) continue;
    for (int scans : {1, 5}) {
      const int index_base = scene_position * 8 + (scans == 1 ? 0 : 4);
      for (int t = 0; t < trials; ++t) {
        scene::ScanParams params;
        params.rings = 128;
        params.azimuths = 1024;
        params.range_noise_std = 0.02;
        params.seed = 900 + 17 * t;

        Eigen::Isometry3d world_target = Eigen::Isometry3d::Identity();
        world_target.translation() = Eigen::Vector3d(0.0, 0.0, 1.6);
        Eigen::Isometry3d world_source = Eigen::Isometry3d::Identity();
        world_source.translation() = Eigen::Vector3d(5.0, 1.0, 1.6);
        world_source.linear() =
            Eigen::AngleAxisd(12.0 * M_PI / 180.0, Eigen::Vector3d::UnitZ()).toRotationMatrix();

        scene::PairOptions options;
        options.target_scans = scans;
        options.seed = 31 * t + 7 * scans + 11;
        const scene::ScanPair pair =
            scene::makeScanPair(entry.scene, params, world_target, world_source, options);

        const bievr::Matrix3X target = scene::toPointMatrix(pair.target);
        const bievr::Matrix3X source = scene::toPointMatrix(pair.source);
        const std::vector<double> target_intensity = scene::toIntensities(pair.target);
        const std::vector<double> source_intensity = scene::toIntensities(pair.source);

        // Deterministic, well spread perturbations.
        std::vector<Eigen::Isometry3d> inits;
        for (const Init& init : kInits) {
          Eigen::Isometry3d guess = pair.T_target_source;
          if (init.offset_m < 0.0) {
            guess = Eigen::Isometry3d::Identity();  // no prior at all
          } else if (init.offset_m > 0.0) {
            const double angle = 0.7 + 0.4 * t;
            guess.translation() += Eigen::Vector3d(init.offset_m * std::cos(angle),
                                                  init.offset_m * std::sin(angle), 0.1 * init.offset_m);
            guess.linear() =
                guess.linear() *
                Eigen::AngleAxisd(init.yaw_deg * M_PI / 180.0 * ((t % 2) ? 1.0 : -1.0),
                                  Eigen::Vector3d::UnitZ())
                    .toRotationMatrix();
          }
          inits.push_back(guess);
        }

        char name[128];
        std::snprintf(name, sizeof(name), "%02d_%s_%dscan_t%d", index_base + t, entry.id, scans, t);
        const std::string path = out_dir + "/" + name + ".bin";
        std::ofstream out(path, std::ios::binary);
        const int32_t nT = static_cast<int32_t>(target.cols());
        const int32_t nM = static_cast<int32_t>(source.cols());
        const int32_t n_init = static_cast<int32_t>(inits.size());
        out.write(reinterpret_cast<const char*>(&nT), sizeof(nT));
        out.write(reinterpret_cast<const char*>(&nM), sizeof(nM));
        out.write(reinterpret_cast<const char*>(&n_init), sizeof(n_init));

        std::vector<double> buffer;
        buffer.reserve(static_cast<size_t>(3 * std::max(nT, nM)));
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < nT; ++c) buffer.push_back(target(r, c));
        }
        writeVec(out, buffer);
        buffer.clear();
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < nM; ++c) buffer.push_back(source(r, c));
        }
        writeVec(out, buffer);

        writeMatrix4(out, pair.T_target_source.matrix());
        for (const Eigen::Isometry3d& guess : inits) writeMatrix4(out, guess.matrix());
        writeVec(out, target_intensity);
        writeVec(out, source_intensity);

        // BIEVR itself, on exactly these inputs.
        std::vector<double> te(inits.size()), re(inits.size()), corr(inits.size()), ms(inits.size());
        std::vector<int32_t> valid(inits.size());
        for (size_t k = 0; k < inits.size(); ++k) {
          bievr::PipelineConfig config;  // library defaults
          config.use_intensity = true;
          const auto start = std::chrono::steady_clock::now();
          const bievr::PipelineResult result =
              bievr::align(target, &target_intensity, source, &source_intensity, inits[k], config);
          const auto stop = std::chrono::steady_clock::now();
          ms[k] = std::chrono::duration<double, std::milli>(stop - start).count();
          scene::poseError(result.T, pair.T_target_source, te[k], re[k]);
          corr[k] = result.correspondence_ratio;
          valid[k] = (result.valid && te[k] < 0.1 && re[k] < 0.5) ? 1 : 0;
          writeMatrix4(out, result.T.matrix());
        }
        writeVec(out, te);
        writeVec(out, re);
        writeVec(out, corr);
        writeVec(out, ms);
        out.write(reinterpret_cast<const char*>(valid.data()),
                  static_cast<std::streamsize>(valid.size() * sizeof(int32_t)));
        out.close();

        std::printf("%-28s target %6d  source %6d  te[0.5m]=%7.1f mm\n", name, nT, nM, te[0] * 1000.0);
        std::fflush(stdout);
      }
    }
  }
  return 0;
}
