/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
**
** Copyright (c) 2010--present, eOn Development Team
** All rights reserved.
**
** Repo:
** https://github.com/TheochemUI/eOn
*/

/// Ported from legacy unittests/utHelperFunctions.cpp to Catch2.

#include "eon/HelperFunctions.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Eigen.h"
#include "eon/EpiCenters.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#include "eon/RandomNumbers.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("getRelevantFile accepts a name with no extension", "[helpers]") {
  namespace fs = std::filesystem;
  const auto dir = fs::temp_directory_path() / "eon_relevant_file";
  fs::create_directories(dir);
  const auto old = fs::current_path();
  fs::current_path(dir);
  REQUIRE(eonc::helpers::getRelevantFile("config") == "config");
  {
    std::ofstream{dir / "config_cp"};
  }
  REQUIRE(eonc::helpers::getRelevantFile("config") == "config_cp");
  fs::current_path(old);
  fs::remove_all(dir);
}

TEST_CASE("enterJobDirectory does not change directory when chdir fails",
          "[helpers]") {
  namespace fs = std::filesystem;
  struct Restore {
    fs::path dir;
    ~Restore() {
      std::error_code ec;
      fs::current_path(dir, ec);
    }
  } restore{fs::current_path()};

  const auto launch = restore.dir;
  const auto root = fs::temp_directory_path() / "eon_enter_job_dir";
  fs::remove_all(root);
  fs::create_directories(root);
  const auto missing = root / "missing";
  const auto file = root / "not_a_dir";
  const auto job = root / "job";
  {
    std::ofstream out{file};
    REQUIRE(out.good());
  }
  fs::create_directories(job);

  auto err = eonc::helpers::enterJobDirectory(missing.string());
  REQUIRE(err.has_value());
  REQUIRE(fs::equivalent(fs::current_path(), launch));

  err = eonc::helpers::enterJobDirectory(file.string());
  REQUIRE(err.has_value());
  REQUIRE(fs::equivalent(fs::current_path(), launch));

  err = eonc::helpers::enterJobDirectory(job.string());
  REQUIRE_FALSE(err.has_value());
  REQUIRE(fs::equivalent(fs::current_path(), job));

  err = eonc::helpers::enterJobDirectory(missing.string());
  REQUIRE(err.has_value());
  REQUIRE(fs::equivalent(fs::current_path(), job));

  fs::current_path(launch);
  fs::remove_all(root);
}

TEST_CASE("stageReturnLog copies a launch log into the job directory",
          "[helpers]") {
  namespace fs = std::filesystem;
  const auto root = fs::temp_directory_path() / "eon_stage_return_log";
  fs::remove_all(root);
  const auto launch = root / "launch";
  const auto job = root / "job";
  fs::create_directories(launch);
  fs::create_directories(job);
  {
    std::ofstream out{launch / "client_quill.log"};
    out << "from-launch\n";
  }
  struct Restore {
    fs::path old;
    fs::path root;
    ~Restore() {
      std::error_code ec;
      fs::current_path(old, ec);
      fs::remove_all(root, ec);
    }
  } restore{fs::current_path(), root};

  fs::current_path(job);
  REQUIRE(eonc::helpers::stageReturnLog(launch.string(), "client_quill.log"));
  {
    std::ifstream in{"client_quill.log"};
    std::string line;
    std::getline(in, line);
    REQUIRE(line == "from-launch");
  }
  {
    std::ofstream out{launch / "client_quill.log"};
    out << "later\n";
  }
  REQUIRE(eonc::helpers::stageReturnLog(launch.string(), "client_quill.log"));
  {
    std::ifstream in{"client_quill.log"};
    std::string line;
    std::getline(in, line);
    REQUIRE(line == "later");
  }
  REQUIRE_FALSE(
      eonc::helpers::stageReturnLog(launch.string(), "client_traceback.log"));
  REQUIRE_FALSE(fs::exists("client_traceback.log"));
  REQUIRE_FALSE(
      eonc::helpers::stageReturnLog(launch.string(), "../outside.log"));

  fs::current_path(launch);
  {
    std::ofstream out{"client_quill.log"};
    out << "live\n";
  }
  REQUIRE(eonc::helpers::stageReturnLog(launch.string(), "client_quill.log"));
  {
    std::ifstream in{"client_quill.log"};
    std::string line;
    std::getline(in, line);
    REQUIRE(line == "live");
  }
}

TEST_CASE("HelperFunctions: random() returns value in [0,1)", "[helpers]") {
  double r = eonc::rng::random();
  REQUIRE_FALSE(std::isnan(r));
  REQUIRE(std::isfinite(r));
  REQUIRE(r >= 0.0);
  REQUIRE(r < 1.0);
}

TEST_CASE("HelperFunctions: random(seed) returns value in [0,1)", "[helpers]") {
  double r = eonc::rng::random(42);
  REQUIRE_FALSE(std::isnan(r));
  REQUIRE(std::isfinite(r));
  REQUIRE(r >= 0.0);
  REQUIRE(r < 1.0);
}

TEST_CASE("HelperFunctions: randomDouble() returns value in [0,1)",
          "[helpers]") {
  double r = eonc::rng::randomDouble();
  REQUIRE_FALSE(std::isnan(r));
  REQUIRE(std::isfinite(r));
  REQUIRE(r >= 0.0);
  REQUIRE(r < 1.0);
}

TEST_CASE("HelperFunctions: loadOrSynthesizeDisplacement from mode (#189/#79)",
          "[helpers][displacement]") {
  // Standalone saddle_search needs displacement without AKMC (#189).
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter initial(pot, params);
  REQUIRE(eonc::io::io_ok(initial.con2matter(std::string("reactant.con"))));
  const long nAtoms = initial.numberOfAtoms();
  REQUIRE(nAtoms > 0);

  const auto tmp =
      std::filesystem::temp_directory_path() / "eon_mode_for_synth.dat";
  {
    FILE *f = fopen(tmp.string().c_str(), "w");
    REQUIRE(f != nullptr);
    for (long i = 0; i < nAtoms; ++i) {
      if (initial.getFixed(i)) {
        fprintf(f, "0 0 0\n");
      } else {
        fprintf(f, "1 0 0\n");
      }
    }
    fclose(f);
  }
  Matter target(pot, params);
  const double scale = 0.1;
  AtomMatrix before = initial.getPositionsCopy();
  REQUIRE(eonc::helpers::loadOrSynthesizeDisplacement(
      target, initial, "missing_displacement.con", tmp.string(), scale));
  // At least one free atom should move from the synthesized mode
  REQUIRE((target.getPositions() - before).norm() > 1e-6);
  std::filesystem::remove(tmp);
}

TEST_CASE("loadOrSynthesizeDisplacement keeps reactant atom ids",
          "[helpers][displacement][mtxr]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter initial(pot, params);
  REQUIRE(eonc::io::io_ok(initial.con2matter(std::string("reactant.con"))));
  const long nAtoms = initial.numberOfAtoms();
  for (long i = 0; i < nAtoms; ++i) {
    initial.setAtomIndex(i, 700 + i);
  }
  const auto disp =
      std::filesystem::temp_directory_path() / "eon_disp_mtxr.con";
  Matter written(pot, params);
  written = initial;
  REQUIRE(eonc::io::io_ok(written.matter2con(disp.string())));
  // Rewrite with sequential ids so the load path cannot cheat off the file.
  Matter sequential(pot, params);
  REQUIRE(eonc::io::io_ok(sequential.con2matter(disp.string())));
  for (long i = 0; i < nAtoms; ++i) {
    sequential.setAtomIndex(i, i);
  }
  REQUIRE(eonc::io::io_ok(sequential.matter2con(disp.string())));

  Matter target(pot, params);
  REQUIRE(eonc::helpers::loadOrSynthesizeDisplacement(
      target, initial, disp.string(), "missing_mode.dat", 0.1));
  for (long i = 0; i < nAtoms; ++i) {
    REQUIRE(target.getAtomIndex(i) == 700 + i);
  }
  std::filesystem::remove(disp);
}

TEST_CASE("loadOrSynthesizeDisplacement starts from the displacement file",
          "[helpers][displacement]") {
  // The server plans a start and writes it to displacement.con. The search
  // has to begin there: not at the minimum, and not at a start rebuilt from
  // the direction file.
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter initial(pot, params);
  REQUIRE(eonc::io::io_ok(initial.con2matter(std::string("reactant.con"))));
  const long nAtoms = initial.numberOfAtoms();
  long moved = -1;
  for (long i = 0; i < nAtoms; ++i) {
    if (!initial.getFixed(i)) {
      moved = i;
      break;
    }
  }
  REQUIRE(moved >= 0);

  AtomMatrix planned = initial.getPositionsCopy();
  planned(moved, 0) += 0.03;
  planned(moved, 1) -= 0.04;
  planned(moved, 2) += 0.12;
  Matter written(pot, params);
  written = initial;
  written.setPositions(planned);
  const auto dir = std::filesystem::temp_directory_path();
  const auto disp = dir / "eon_disp_start.con";
  const auto modeFile = dir / "eon_disp_start_mode.dat";
  REQUIRE(eonc::io::io_ok(written.matter2con(disp.string())));
  {
    // A direction that would give a different start if it were used.
    FILE *f = fopen(modeFile.string().c_str(), "w");
    REQUIRE(f != nullptr);
    for (long i = 0; i < nAtoms; ++i) {
      fprintf(f, i == moved ? "1 0 0\n" : "0 0 0\n");
    }
    fclose(f);
  }

  Matter target(pot, params);
  REQUIRE(eonc::helpers::loadOrSynthesizeDisplacement(
      target, initial, disp.string(), modeFile.string(), 0.5));
  const AtomMatrix got = target.getPositions();
  REQUIRE((got - planned).cwiseAbs().maxCoeff() < 1e-5);
  REQUIRE((got - initial.getPositions()).norm() ==
          Catch::Approx(0.13).epsilon(1e-4));
  std::filesystem::remove(disp);
  std::filesystem::remove(modeFile);
}

namespace {
// Three atoms in an 8 A box: free, fixed along x and z, fixed. Every
// coordinate is a binary fraction, so wrapping and differences are exact.
struct ThreeAtoms {
  Parameters params;
  std::shared_ptr<Potential> pot;
  Matter initial;

  ThreeAtoms()
      : pot{eonc::helpers::sharePotential(
            eonc::helpers::makePotential(PotType::LJ, params))},
        initial{pot, params} {
    initial.resize(3);
    initial.setCell(8.0 * Eigen::Matrix3d::Identity());
    AtomMatrix pos(3, 3);
    pos << 7.75, 4.0, 4.0, 2.0, 2.0, 2.0, 6.0, 6.0, 2.0;
    initial.setPositions(pos);
    initial.setFixedMask(1, {true, false, true});
    initial.setFixed(2, 1);
  }

  Matter moved(const AtomMatrix &by) const {
    Matter start(initial);
    start.setPositions(initial.getPositions() + by);
    return start;
  }
};

struct ModeFile {
  std::filesystem::path path =
      std::filesystem::temp_directory_path() / "eon_search_direction.dat";
  explicit ModeFile(const std::string &text) { std::ofstream{path} << text; }
  ~ModeFile() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
};
} // namespace

TEST_CASE("searchDirection points from the minimum to the start",
          "[helpers][direction]") {
  const ThreeAtoms system;
  // The first atom crosses the periodic face at x = 8. The other two are
  // displaced on fixed axes as well, as a stale displacement.con has them.
  AtomMatrix by(3, 3);
  by << 0.375, 0.0, -0.5, 0.75, 1.5, 0.875, 0.5, 0.5, 0.5;
  const Matter start = system.moved(by);
  AtomMatrix expected(3, 3);
  expected << 0.375, 0.0, -0.5, 0.0, 1.5, 0.0, 0.0, 0.0, 0.0;
  expected /= 1.625; // sqrt(0.375^2 + 0.5^2 + 1.5^2)

  // The norm and the quotient are rounded once each.
  constexpr double rounding = 1e-15;
  const AtomMatrix missing = eonc::helpers::searchDirection(
      start, system.initial, "missing_direction.dat");
  CHECK((missing - expected).cwiseAbs().maxCoeff() < rounding);

  // A file whose vector lies on fixed axes holds no direction.
  const ModeFile useless("0 0 0\n1 0 0\n0 0 1\n");
  const AtomMatrix fromStart = eonc::helpers::searchDirection(
      start, system.initial, useless.path.string());
  CHECK((fromStart - expected).cwiseAbs().maxCoeff() < rounding);

  // No file and no displacement: there is no direction to return.
  CHECK(eonc::helpers::searchDirection(system.initial, system.initial,
                                       "missing_direction.dat")
            .norm() == 0.0);
}

TEST_CASE("searchDirection returns the mode of the file as it is",
          "[helpers][direction]") {
  const ThreeAtoms system;
  AtomMatrix by = AtomMatrix::Zero(3, 3);
  by(0, 0) = 0.375;
  const ModeFile file("0 0.6 0\n0 0.25 0\n0 0 0\n");
  const AtomMatrix mode = eonc::helpers::searchDirection(
      system.moved(by), system.initial, file.path.string());
  AtomMatrix expected(3, 3);
  expected << 0.0, 0.6, 0.0, 0.0, 0.25, 0.0, 0.0, 0.0, 0.0;
  CHECK((mode - expected).norm() == 0.0);
}

TEST_CASE("randomDirection follows random_seed and leaves fixed axes alone",
          "[helpers][direction][rng]") {
  const ThreeAtoms system;
  const auto draw = [&](long seed) {
    eonc::rng::random(seed);
    return eonc::helpers::randomDirection(system.initial);
  };
  const AtomMatrix first = draw(11);
  CHECK(first.norm() == Catch::Approx(1.0).epsilon(1e-14));
  for (int axis = 0; axis < 3; ++axis) {
    CHECK(first(0, axis) != 0.0);
  }
  CHECK(first(1, 0) == 0.0);
  CHECK(first(1, 1) != 0.0);
  CHECK(first(1, 2) == 0.0);
  CHECK(first.row(2).norm() == 0.0);
  CHECK((draw(11) - first).norm() == 0.0);
  CHECK((draw(12) - first).norm() > 1e-3);
  CHECK(eonc::helpers::movesFreeAxes(system.initial, first));

  AtomMatrix blocked = AtomMatrix::Zero(3, 3);
  blocked(1, 0) = 1.0;
  blocked(2, 2) = 1.0;
  CHECK_FALSE(eonc::helpers::movesFreeAxes(system.initial, blocked));
}

TEST_CASE("HelperFunctions: randomDouble(max) respects upper bound",
          "[helpers]") {
  double r = eonc::rng::randomDouble(5.0);
  REQUIRE(std::isfinite(r));
  REQUIRE(r >= 0.0);
  REQUIRE(r <= 5.0);
}

TEST_CASE("HelperFunctions: randomInt(lo, hi) respects bounds and uniformity",
          "[helpers]") {
  eonc::rng::random(42);
  std::array<int, 4> counts{0, 0, 0, 0};
  constexpr int N = 4000;
  for (int trial = 0; trial < N; trial++) {
    long r = eonc::rng::randomInt(1, 4);
    REQUIRE(r >= 1);
    REQUIRE(r <= 4);
    counts[static_cast<size_t>(r - 1)]++;
  }
  // Exact uniform sampling puts ~1000 in each bucket (lround gave ~667 on
  // ends).
  for (int c : counts) {
    REQUIRE(c > 850);
    REQUIRE(c < 1150);
  }
  REQUIRE(eonc::rng::randomInt(5, 5) == 5);
}

TEST_CASE("ran2 streams are independent across threads", "[helpers][rng]") {
  std::atomic<int> bad{0};
  auto worker = [&](long seed) {
    eonc::rng::random(seed);
    for (int i = 0; i < 2000; ++i) {
      const double r = eonc::rng::random();
      if (!(r > 0.0 && r < 1.0)) {
        ++bad;
      }
    }
  };
  std::thread a(worker, 11);
  std::thread b(worker, 17);
  a.join();
  b.join();
  REQUIRE(bad.load() == 0);
}

TEST_CASE("SaddleSearchJob listed_atoms moves a free atom",
          "[helpers][job][listed_atoms]") {
  // SaddleSearchJob / ProcessSearchJob call applyClientDisplacement
  // when client_displace_type = listed_atoms.
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::saddle_search_options(params).displace_type =
      std::string(eonc::EpiCenters::DISP_LISTED_ATOMS);
  ParametersLoadAccess::saddle_search_options(params).displace_atom_list = {0};
  ParametersLoadAccess::saddle_search_options(params).displace_radius = 0.0;
  ParametersLoadAccess::saddle_search_options(params).displace_magnitude = 0.2;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter initial(pot, params);
  initial.resize(2);
  AtomMatrix pos(2, 3);
  pos << 0.0, 0.0, 0.0, 5.0, 0.0, 0.0;
  initial.setPositions(pos);
  initial.setFixed(1, 1);
  Matrix3d cell = Matrix3d::Identity() * 20.0;
  initial.setCell(cell);

  Matter target(pot, params);
  AtomMatrix mode;
  REQUIRE(
      eonc::helpers::applyClientDisplacement(target, initial, params, &mode));
  const AtomMatrix delta = target.getPositions() - initial.getPositions();
  REQUIRE(delta.row(0).norm() > 0.0);
  REQUIRE(delta.row(1).norm() == Catch::Approx(0.0));
  REQUIRE_FALSE(initial.getFixed(0));
}

TEST_CASE("applyClientDisplacement load type is a no-op",
          "[helpers][listed_atoms]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::saddle_search_options(params).displace_type =
      std::string(eonc::EpiCenters::DISP_LOAD);
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter initial(pot, params);
  initial.resize(1);
  AtomMatrix pos(1, 3);
  pos << 0.0, 0.0, 0.0;
  initial.setPositions(pos);
  Matter target(pot, params);
  REQUIRE_FALSE(
      eonc::helpers::applyClientDisplacement(target, initial, params, nullptr));
}

TEST_CASE("HelperFunctions: gaussRandom() produces finite values",
          "[helpers]") {
  double avg = 1.0, sd = 0.1;
  double r = eonc::rng::gaussRandom(avg, sd);
  REQUIRE(std::isfinite(r));
  // Within 6 sigma (extremely unlikely to fail)
  REQUIRE(r > avg - 6.0 * sd);
  REQUIRE(r < avg + 6.0 * sd);
}

TEST_CASE("HelperFunctions: split_string_int parses CSV", "[helpers]") {
  auto result = eonc::helpers::split_string_int("1,2,3", ",");
  REQUIRE(result.size() == 3);
  REQUIRE(result[0] == 1);
  REQUIRE(result[1] == 2);
  REQUIRE(result[2] == 3);
}

TEST_CASE("HelperFunctions: split_string_int empty string", "[helpers]") {
  auto result = eonc::helpers::split_string_int("", ",");
  REQUIRE(result.empty());
}

TEST_CASE("HelperFunctions: maxAtomMotionV", "[helpers]") {
  Eigen::VectorXd v(6);
  v << 1.0, 0.0, 0.0, 0.0, 3.0, 4.0;
  double maxMotion = eonc::geometry::maxAtomMotionV(v);
  REQUIRE(maxMotion == Catch::Approx(5.0));
}

TEST_CASE("HelperFunctions: convergenceMetricLabel known spellings",
          "[helpers][convergence]") {
  REQUIRE(eonc::helpers::convergenceMetricLabel("norm") == "||Force||");
  REQUIRE(eonc::helpers::convergenceMetricLabel("rms") == "RMS force");
  REQUIRE(eonc::helpers::convergenceMetricLabel("max_atom") ==
          "Max atom force");
  REQUIRE(eonc::helpers::convergenceMetricLabel("max_component") ==
          "Max force comp");
  REQUIRE_FALSE(eonc::helpers::convergenceMetricLabel("typo").has_value());
}

TEST_CASE("HelperFunctions: requireKnownConvergenceMetric throws on typo",
          "[helpers][convergence]") {
  REQUIRE_NOTHROW(
      eonc::helpers::requireKnownConvergenceMetric("norm", "[test]"));
  REQUIRE_NOTHROW(
      eonc::helpers::requireKnownConvergenceMetric("rms", "[test]"));
  REQUIRE_THROWS_AS(
      eonc::helpers::requireKnownConvergenceMetric("nope", "[test]"),
      std::invalid_argument);
  try {
    eonc::helpers::requireKnownConvergenceMetric("nope", "[test]");
    FAIL("expected throw");
  } catch (const std::invalid_argument &e) {
    REQUIRE_THAT(std::string(e.what()), Catch::Matchers::ContainsSubstring(
                                            "unknown convergence_metric"));
    REQUIRE_THAT(std::string(e.what()),
                 Catch::Matchers::ContainsSubstring("nope"));
  }
}

} // namespace tests
