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

#include "eon/Prefactor.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Matter.h"

#ifdef WITH_RGSADDLE
#include <rgsaddle.h>
#endif

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

static std::pair<std::shared_ptr<Matter>, Parameters> makeLJCluster() {
  auto params = std::make_shared<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, *params));
  std::shared_ptr<Matter> m(new Matter(pot, *params),
                            [params](Matter *owned) { delete owned; });
  m->con2matter(std::string("reactant.con"));
  return {m, *params};
}

// One atom in a double well along x, harmonic around each stationary point,
// so finite differences give the curvatures to rounding. The side modes have
// one stiffness at the minima and at the saddle.
class DoubleWellPot final : public eonc::Potential {
public:
  explicit DoubleWellPot(double side)
      : Potential(PotType::UNKNOWN),
        side_(side) {}

  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override {
    static_cast<void>(nAtoms);
    static_cast<void>(atomicNrs);
    static_cast<void>(box);
    const double x = positions[0] - 10.0;
    const double y = positions[1] - 10.0;
    const double z = positions[2] - 10.0;
    const bool top = std::abs(x) < 0.5;
    const double well = x < 0.0 ? x + 1.0 : x - 1.0;
    forces[0] = top ? 3.0 * x : -4.0 * well;
    forces[1] = -side_ * y;
    forces[2] = -side_ * z;
    *energy = (top ? 1.0 - 1.5 * x * x : 2.0 * well * well) +
              0.5 * side_ * (y * y + z * z);
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }

private:
  double side_;
};

// The forward prefactor of the double well. getPrefactors writes its tables
// into the working directory.
static double wellPrefactor(std::string_view rate, double temperature,
                            double side) {
  namespace fs = std::filesystem;
  struct Workdir {
    fs::path original{fs::current_path()};
    fs::path dir{
        fs::temp_directory_path() /
        ("eon_prefactor_well_" +
         std::to_string(
             std::chrono::steady_clock::now().time_since_epoch().count()))};
    Workdir() {
      fs::create_directories(dir);
      fs::current_path(dir);
    }
    ~Workdir() {
      std::error_code ec;
      fs::current_path(original, ec);
      fs::remove_all(dir, ec);
    }
  } workdir;

  Parameters params;
  ParametersLoadAccess::main_options(params).temperature = temperature;
  auto &options = ParametersLoadAccess::prefactor_options(params);
  options.rate = rate;
  options.filter_scheme = eonc::Prefactor::FILTER_CUTOFF;
  auto pot = std::make_shared<DoubleWellPot>(side);
  auto at = [&](double x) {
    auto matter = std::make_unique<Matter>(pot, params);
    matter->resize(1);
    matter->setAtomicNr(0, 1);
    matter->setMass(0, 1.0);
    matter->setCell(Matrix3d::Identity() * 20.0);
    AtomMatrix position(1, 3);
    position << x, 10.0, 10.0;
    matter->setPositions(position);
    return matter;
  };
  const auto min1 = at(9.0);
  const auto saddle = at(10.0);
  const auto min2 = at(11.0);
  double pref1 = 0.0;
  double pref2 = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, min1.get(), saddle.get(),
                                         min2.get(), pref1, pref2) == 0);
  REQUIRE_THAT(pref2, Catch::Matchers::WithinRel(pref1, 1e-10));
  return pref1;
}

TEST_CASE("The quasi-quantum prefactor becomes the harmonic one when hot",
          "[prefactor]") {
  // hbar omega / (2 kB T) of the well mode is 0.0075 at 1e5 K, and the ratio
  // is sinh(x) / x = 1 + 9.4e-6. The side modes cancel.
  const double quantum = wellPrefactor(eonc::Prefactor::RATE_QQHTST, 1e5, 1.0);
  const double classical = wellPrefactor(eonc::Prefactor::RATE_HTST, 1e5, 1.0);
  REQUIRE_THAT(quantum, Catch::Matchers::WithinRel(classical, 1e-5));
}

TEST_CASE("Modes that the saddle shares cancel from a cold prefactor",
          "[prefactor]") {
  // At 2 K, hbar omega / (2 kB T) is 188 for a stiffness of 1 and 1186 for
  // 40, where sinh is infinite.
  const double soft = wellPrefactor(eonc::Prefactor::RATE_QQHTST, 2.0, 1.0);
  const double stiff = wellPrefactor(eonc::Prefactor::RATE_QQHTST, 2.0, 40.0);
  REQUIRE(std::isfinite(soft));
  REQUIRE_THAT(stiff, Catch::Matchers::WithinRel(soft, 1e-10));
}

TEST_CASE("getPrefactors rejects a null Matter", "[prefactor]") {
  Parameters params;
  double pref1 = 0.0;
  double pref2 = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, nullptr, nullptr, nullptr,
                                         pref1, pref2) == -1);
}

TEST_CASE("cutoff filter with no displacement reports no moved atoms",
          "[prefactor]") {
  auto [min1, params] = makeLJCluster();
  auto pot = min1->getPotential();
  auto saddle = std::make_shared<Matter>(pot, params);
  auto min2 = std::make_shared<Matter>(pot, params);
  *saddle = *min1;
  *min2 = *min1;
  ParametersLoadAccess::prefactor_options(params).filter_scheme =
      eonc::Prefactor::FILTER_CUTOFF;
  ParametersLoadAccess::prefactor_options(params).min_displacement = 100.0;
  double pref1 = 0.0;
  double pref2 = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, min1.get(), saddle.get(),
                                         min2.get(), pref1, pref2) == -1);
}

TEST_CASE("movedAtoms includes the displaced atom and a neighbor",
          "[prefactor]") {
  auto [min1, params] = makeLJCluster();
  auto pot = min1->getPotential();
  auto saddle = std::make_shared<Matter>(pot, params);
  auto min2 = std::make_shared<Matter>(pot, params);
  *saddle = *min1;
  *min2 = *min1;
  AtomMatrix pos = saddle->getPositions();
  pos.row(1) += Eigen::RowVector3d(0.6, 0.0, 0.0);
  saddle->setPositions(pos);
  ParametersLoadAccess::prefactor_options(params).min_displacement = 0.2;
  ParametersLoadAccess::prefactor_options(params).within_radius = 3.3;
  VectorXi moved =
      eonc::Prefactor::movedAtoms(params, min1.get(), saddle.get(), min2.get());
  REQUIRE(moved.size() > 1);
  bool sawDisplaced = false;
  for (int i = 0; i < moved.size(); ++i) {
    if (moved[i] == 1) {
      sawDisplaced = true;
    }
  }
  REQUIRE(sawDisplaced);
}

TEST_CASE("movedAtomsPct pulls in neighbors inside the radius", "[prefactor]") {
  auto [min1, params] = makeLJCluster();
  auto pot = min1->getPotential();
  auto saddle = std::make_shared<Matter>(pot, params);
  auto min2 = std::make_shared<Matter>(pot, params);
  *saddle = *min1;
  *min2 = *min1;
  AtomMatrix pos = saddle->getPositions();
  pos.row(2) += Eigen::RowVector3d(0.0, 0.8, 0.0);
  saddle->setPositions(pos);
  ParametersLoadAccess::prefactor_options(params).filter_fraction = 0.5;
  ParametersLoadAccess::prefactor_options(params).within_radius = 4.0;
  VectorXi moved = eonc::Prefactor::movedAtomsPct(params, min1.get(),
                                                  saddle.get(), min2.get());
  REQUIRE(moved.size() > 1);
}

TEST_CASE("allFreeAtoms drops fixed rows", "[prefactor]") {
  auto [matter, params] = makeLJCluster();
  static_cast<void>(params);
  matter->setFixed(0, true);
  VectorXi free = eonc::Prefactor::allFreeAtoms(matter.get());
  REQUIRE(free.size() == matter->numberOfAtoms() - 1);
  for (int i = 0; i < free.size(); ++i) {
    REQUIRE(free[i] != 0);
  }
}

TEST_CASE("logFreqs appends a wrapped frequency table", "[prefactor]") {
  namespace fs = std::filesystem;
  const auto original = fs::current_path();
  const auto dir =
      fs::temp_directory_path() /
      ("eon_prefactor_freqs_" +
       std::to_string(
           std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::create_directories(dir);
  fs::current_path(dir);
  VectorXd freqs(6);
  freqs << 1.0, 2.0, 3.0, 4.0, 5.0, 6.0;
  eonc::Prefactor::logFreqs(freqs, "minimum 1");
  fs::current_path(original);
  std::string text;
  {
    std::ifstream in(dir / "freqs.dat");
    std::stringstream buf;
    buf << in.rdbuf();
    text = buf.str();
  }
  fs::remove_all(dir);
  REQUIRE(text.find("minimum 1") != std::string::npos);
  REQUIRE(text.find("1.000000") != std::string::npos);
  REQUIRE(text.find("6.000000") != std::string::npos);
}

TEST_CASE("movedAtomsPct excludes reactant-frozen atoms from denominator and "
          "within_radius neighbors",
          "[prefactor][frozen]") {
  auto [min1, params] = makeLJCluster();
  auto pot = min1->getPotential();
  auto saddle = std::make_shared<Matter>(pot, params);
  auto min2 = std::make_shared<Matter>(pot, params);
  *saddle = *min1;
  *min2 = *min1;

  // Freeze atom 0 in min1 only, leave it free in saddle, and displace it
  // heavily alongside a small displacement on free atom 1.
  min1->setFixed(0, true);
  AtomMatrix pos = saddle->getPositions();
  pos.row(0) += Eigen::RowVector3d(5.0, 0.0, 0.0);
  pos.row(1) += Eigen::RowVector3d(0.5, 0.0, 0.0);
  saddle->setPositions(pos);

  ParametersLoadAccess::prefactor_options(params).filter_scheme =
      eonc::Prefactor::FILTER_FRACTION;
  ParametersLoadAccess::prefactor_options(params).filter_fraction = 0.9;
  ParametersLoadAccess::prefactor_options(params).within_radius = 100.0;

  VectorXi moved = eonc::Prefactor::movedAtomsPct(params, min1.get(),
                                                  saddle.get(), min2.get());
  REQUIRE(moved.size() >= 1);
  for (int i = 0; i < moved.size(); ++i) {
    REQUIRE(moved[i] != 0);
  }

  // Also verify with within_radius = 0 that only atom 1 is selected (not
  // unmoved atoms pulled in by an inflated denominator).
  ParametersLoadAccess::prefactor_options(params).within_radius = 0.0;
  VectorXi movedOnly = eonc::Prefactor::movedAtomsPct(params, min1.get(),
                                                      saddle.get(), min2.get());
  REQUIRE(movedOnly.size() == 1);
  REQUIRE(movedOnly[0] == 1);
}

#if defined(WITH_RGSADDLE) && RGSADDLE_ABI_MINOR >= 80
TEST_CASE("HTST prefactor delegates to rgsaddle and caches the saddle Hessian",
          "[prefactor][rgsaddle]") {
  rgsaddle_version_t stamp{};
  REQUIRE(rgsaddle_abi_stamp(&stamp) == RGSADDLE_OK);
  if (stamp.minor < 80) {
    return;
  }

  Parameters params;
  auto &options = ParametersLoadAccess::prefactor_options(params);
  options.rate = eonc::Prefactor::RATE_HTST;
  options.filter_scheme = eonc::Prefactor::FILTER_CUTOFF;
  ParametersLoadAccess::hessian_options(params).fd_scheme = "central";
  // Dyadic step makes 9.0 +- h and 11.0 +- h exact in binary64, eliminating
  // decimal rounding asymmetry between the two symmetric wells.
  ParametersLoadAccess::main_options(params).finiteDifference = 1.0 / 1024.0;

  auto pot = std::make_shared<DoubleWellPot>(2.5);
  auto at = [&](double x) {
    auto matter = std::make_unique<Matter>(pot, params);
    matter->resize(1);
    matter->setAtomicNr(0, 1);
    matter->setMass(0, 1.0);
    matter->setCell(Matrix3d::Identity() * 20.0);
    AtomMatrix position(1, 3);
    position << x, 10.0, 10.0;
    matter->setPositions(position);
    return matter;
  };
  auto min1 = at(9.0);
  auto saddle = at(10.0);
  auto min2 = at(11.0);

  const size_t before = pot->forceCallCounter;
  double pref1 = 0.0;
  double pref2 = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, min1.get(), saddle.get(),
                                         min2.get(), pref1, pref2) == 0);
  const size_t calls = pot->forceCallCounter - before;

  // Central FD on 3 DOF is 6 calls per geometry: min1 (6) + saddle (6) +
  // min2 (6) = 18; saddle must not be re-evaluated on the second direction.
  REQUIRE(calls == 18);
  REQUIRE_THAT(pref2, Catch::Matchers::WithinRel(pref1, 1e-12));

  // Analytical Vineyard prefactor: sqrt(4 * 2.5 * 2.5 / (2.5 * 2.5)) /
  // (2 * pi * timeUnitS) = 2 / (2 * pi * 1.0180505717871193e-14).
  const double expected =
      2.0 / (2.0 * std::numbers::pi * 10.180505717871193e-15);
  REQUIRE_THAT(pref1, Catch::Matchers::WithinRel(expected, 1e-8));

  // Reject a displaced non-saddle point (positive curvature along x).
  options.min_displacement = 0.05;
  auto notSaddle = at(9.1);
  double bad1 = 0.0;
  double bad2 = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, min1.get(), notSaddle.get(),
                                         min2.get(), bad1, bad2) == -1);
}
#endif

} /* namespace tests */
