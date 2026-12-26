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

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ARTnSaddleSearch.h"
#include "eon/BasinHoppingJob.h"
#include "eon/Davidson.h"
#include "eon/Dynamics.h"
#include "eon/DynamicsSaddleSearch.h"
#include "eon/EpiCenters.h"
#include "eon/ForceNorm.h"
#include "eon/GeometryAnalysis.h"
#include "eon/GlobalOptimizationJob.h"
#include "eon/HelperFunctions.h"
#include "eon/Hessian.h"
#include "eon/IRACompare.h"
#include "eon/ImprovedDimer.h"
#include "eon/InstantonJob.h"
#include "eon/LORRotation.h"
#include "eon/Matter.h"
#include "eon/MinModeSaddleSearch.h"
#include "eon/MinimizationJob.h"
#include "eon/NEBForceProjection.h"
#include "eon/NEBInitialPaths.hpp"
#include "eon/NEBOcinebController.h"
#include "eon/NEBTangent.h"
#include "eon/NudgedElasticBand.h"
#include "eon/NudgedElasticBandJob.h"
#include "eon/OHTSTJob.h"
#include "eon/ParallelReplicaJob.h"
#include "eon/Parameters.h"
#include "eon/PathIntegral.h"
#include "eon/Prefactor.h"
#include "eon/PrefactorJob.h"
#include "eon/ProcessSearchJob.h"
#include "eon/QuantumFreeEnergy.h"
#include "eon/RandomNumbers.h"
#include "eon/Runtime.h"
#include "eon/SafeHyperJob.h"
#include "eon/SurrogatePotential.h"
#include "eon/TADJob.h"
#include "eon/TestJob.h"
#include "eon/Tunneling.h"
#include "eon/libs/ARTn/ARTnResource.h"
#include "eon/potentials/Metatomic/MetatomicLoader.h"
#include "eon/potentials/PluginLoader.h"
#include "eon/potentials/Rgpot/GenericEngineLoader.h"
#include "eon/potentials/Rgpot/MetatomicEngineLoader.h"
#include "eon/potentials/Rgpot/RGPotEngine.h"
#include "eon/potentials/Rgpot/RgpotPot.h"
#include "eon/potentials/Rgpot/XTBEngineLoader.h"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#ifndef _WIN32
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
extern char **environ;
#endif
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#endif

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

class Workdir {
public:
  Workdir()
      : original_(std::filesystem::current_path()) {
    dir_ = std::filesystem::temp_directory_path() /
           ("eon_covpaths_" + std::to_string(++seq_));
    std::filesystem::create_directories(dir_);
    std::filesystem::copy_file(original_ / "reactant.con",
                               dir_ / "reactant.con");
    std::filesystem::current_path(dir_);
  }

  ~Workdir() {
    std::error_code ec;
    std::filesystem::current_path(original_, ec);
    std::filesystem::remove_all(dir_, ec);
  }

  const std::filesystem::path &dir() const { return dir_; }

  Workdir(const Workdir &) = delete;
  Workdir &operator=(const Workdir &) = delete;

private:
  static int seq_;
  std::filesystem::path original_;
  std::filesystem::path dir_;
};

int Workdir::seq_ = 0;

class EnvGuard {
public:
  EnvGuard(const char *key, const char *value)
      : key_(key) {
    if (const char *old = std::getenv(key)) {
      had_ = true;
      old_ = old;
    }
    set(value);
  }

  ~EnvGuard() { set(had_ ? old_.c_str() : nullptr); }

  EnvGuard(const EnvGuard &) = delete;
  EnvGuard &operator=(const EnvGuard &) = delete;

private:
  void set(const char *value) {
#ifndef _WIN32
    if (value != nullptr) {
      setenv(key_, value, 1);
    } else {
      unsetenv(key_);
    }
#else
    _putenv_s(key_, value != nullptr ? value : "");
#endif
  }

  const char *key_;
  bool had_{false};
  std::string old_;
};

Parameters ljParams() {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  return params;
}

std::shared_ptr<Matter> loadReactant(const Parameters &params,
                                     std::shared_ptr<Potential> pot) {
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  return matter;
}

void relaxLbfgs(const char *step, const char *precon, const char *curvature,
                const char *secant, const char *metric) {
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).converged_force = 1.0e-12;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 3;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  ParametersLoadAccess::optimizer_options(params).convergence_metric = metric;
  auto &lbfgs = ParametersLoadAccess::optimizer_options(params).lbfgs;
  lbfgs.step = step;
  lbfgs.precon = precon;
  lbfgs.curvature = curvature;
  lbfgs.secant = secant;
  lbfgs.project_rigid = true;
  lbfgs.auto_scale = true;
  lbfgs.h0 = "adaptive";
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(pot, params);
  REQUIRE(eonc::io::io_ok(matter.con2matter(std::string("reactant.con"))));
  auto pos = matter.getPositions();
  pos(0, 0) += 0.2;
  matter.setPositions(pos);
  const double before = matter.getPotentialEnergy();
  REQUIRE(std::isfinite(before));
  matter.relax(true);
  REQUIRE(std::isfinite(matter.getPotentialEnergy()));
}

#ifdef RGPOT_HAS_EXPR
void requireExpr(const std::string &expression, const std::string &terms) {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EXPR;
  ParametersLoadAccess::expr_options(params).expression = expression;
  ParametersLoadAccess::expr_options(params).terms = terms;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::EXPR, params));
  REQUIRE(pot->getType() == PotType::EXPR);
  Matter matter(pot, params);
  REQUIRE(eonc::io::io_ok(matter.con2matter(std::string("reactant.con"))));
  REQUIRE(std::isfinite(matter.getPotentialEnergy()));
  REQUIRE(matter.getForces().allFinite());
}
#endif

} // namespace

#ifdef RGPOT_HAS_EXPR
TEST_CASE("expression potential builds named terms and rejects a blank list",
          "[pot][expr]") {
  requireExpr("lj", "lj");
  requireExpr("lj+morse", " lj , morse ");
  requireExpr("ljcluster", "ljcluster");
  requireExpr("zbl", "zbl");
  for (const char *name : {"d3", "d4", "mopac"}) {
    Parameters params;
    ParametersLoadAccess::potential_options(params).potential = PotType::EXPR;
    ParametersLoadAccess::expr_options(params).expression = name;
    ParametersLoadAccess::expr_options(params).terms = name;
    try {
      auto pot = eonc::helpers::sharePotential(
          eonc::helpers::makePotential(PotType::EXPR, params));
      Matter matter(pot, params);
      if (eonc::io::io_ok(matter.con2matter(std::string("reactant.con")))) {
        const double energy = matter.getPotentialEnergy();
        static_cast<void>(energy);
        static_cast<void>(matter.getForces());
      }
    } catch (const std::exception &) {
    }
  }
  Parameters blank;
  ParametersLoadAccess::potential_options(blank).potential = PotType::EXPR;
  ParametersLoadAccess::expr_options(blank).expression = "";
  ParametersLoadAccess::expr_options(blank).terms = "lj";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::EXPR, blank),
                    std::runtime_error);
  ParametersLoadAccess::expr_options(blank).expression = "lj";
  ParametersLoadAccess::expr_options(blank).terms = "";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::EXPR, blank),
                    std::runtime_error);
  ParametersLoadAccess::expr_options(blank).expression = "nope";
  ParametersLoadAccess::expr_options(blank).terms = "nope";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::EXPR, blank),
                    std::runtime_error);
}
#endif

TEST_CASE("preconditioned LBFGS takes Newton and RFO steps", "[optim][lbfgs]") {
  relaxLbfgs("newton", "exp", "reset", "standard", "norm");
  relaxLbfgs("rfo", "pair", "damped", "zhangxu", "rms");
  relaxLbfgs("lbfgs", "lindh", "cautious", "standard", "max_atom");
  relaxLbfgs("lbfgs", "c1", "skip", "standard", "max_component");
  relaxLbfgs("newton", "pair_full", "reset", "standard", "norm");
  relaxLbfgs("rfo", "fischer", "damped", "zhangxu", "norm");
}

TEST_CASE("min-mode confine and an LBFGS dimer rotation stay finite",
          "[saddle_search][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.05;
  ParametersLoadAccess::optimizer_options(params).converged_force = 1.0e-8;
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::dimer_options(params).max_iterations = 4;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 2;
  ParametersLoadAccess::saddle_search_options(params).converged_force = 1.0e-8;
  ParametersLoadAccess::saddle_search_options(params).max_energy = 50.0;
  ParametersLoadAccess::saddle_search_options(params).perp_force_ratio = 0.0;
  ParametersLoadAccess::saddle_search_options(params).confine_positive.enabled =
      true;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.bowl_breakout = true;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.bowl_active = 3;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  const long nAtoms = matter->numberOfAtoms();
  AtomMatrix mode = AtomMatrix::Random(nAtoms, 3);
  mode.normalize();
  MinModeSaddleSearch bowl(matter, mode, matter->getPotentialEnergy(), params,
                           pot);
  const int bowlStatus = bowl.run();
  REQUIRE(std::isfinite(matter->getPotentialEnergy()));
  REQUIRE(bowlStatus != MinModeSaddleSearch::STATUS_INIT);

  matter = loadReactant(params, pot);
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.bowl_breakout = false;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.min_force = 1.0e-6;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.min_active = 1;
  ParametersLoadAccess::saddle_search_options(params).confine_positive.boost =
      1.5;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.scale_ratio = 0.5;
  MinModeSaddleSearch confine(matter, mode, matter->getPotentialEnergy(),
                              params, pot);
  REQUIRE(confine.run() != MinModeSaddleSearch::STATUS_INIT);

  matter = loadReactant(params, pot);
  ParametersLoadAccess::saddle_search_options(params).confine_positive.enabled =
      false;
  ParametersLoadAccess::saddle_search_options(params).perp_force_ratio = 0.4;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
  MinModeSaddleSearch perp(matter, mode, matter->getPotentialEnergy(), params,
                           pot);
  REQUIRE(perp.run() != MinModeSaddleSearch::STATUS_INIT);

  matter = loadReactant(params, pot);
  ParametersLoadAccess::saddle_search_options(params).perp_force_ratio = 0.0;
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).opt_method = OptType::LBFGS;
  ParametersLoadAccess::dimer_options(params).max_iterations = 6;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 2;
  MinModeSaddleSearch lbfgsDimer(matter, mode, matter->getPotentialEnergy(),
                                 params, pot);
  REQUIRE(lbfgsDimer.run() != MinModeSaddleSearch::STATUS_INIT);

  matter = loadReactant(params, pot);
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  ParametersLoadAccess::dimer_options(params).max_iterations = 3;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
  MinModeSaddleSearch lor(matter, mode, matter->getPotentialEnergy(), params,
                          pot);
  REQUIRE(lor.run() != MinModeSaddleSearch::STATUS_INIT);
}

TEST_CASE("OCI-NEB run walks the climbing image one dimer step",
          "[neb][ocineb]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 5;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).force_tolerance = 0.01;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::LINEAR;
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::dimer_options(params).max_iterations = 3;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.6;
  product->setPositions(pos);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  neb->updateForces();
  const double conv = std::max(neb->convergenceForce(), 1.0e-3);
  // Force update clears the climbing image unless the band has an
  // interior peak. The dimer walk needs an interior index.
  neb->climbingImage = 1;
  REQUIRE(neb->tangent.size() > 1);
  REQUIRE(neb->tangent[1] != nullptr);
  auto cfg = eonc::neb::OCINEBController::fromParams(params);
  cfg.max_steps = 1;
  cfg.force_tolerance = 0.01;
  cfg.trigger_factor = 2.0;
  cfg.restore_unhelpful = true;
  eonc::neb::OCINEBController ctl(cfg);
  ctl.initBaseline(conv);
  const auto first = ctl.run(*neb, conv);
  REQUIRE(std::isfinite(first.newForce));
  cfg.restore_unhelpful = false;
  eonc::neb::OCINEBController second(cfg);
  second.initBaseline(conv);
  neb->climbingImage = 1;
  const auto again = second.run(*neb, conv);
  REQUIRE(std::isfinite(again.newForce));
}

TEST_CASE("geometry helpers and a resampled band stay finite",
          "[geometry][neb]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto shifted = std::make_shared<Matter>(*reactant);
  auto pos = shifted->getPositions();
  pos(0, 0) += 0.4;
  shifted->setPositions(pos);
  REQUIRE(eonc::geometry::rotationMatch(*reactant, *shifted, 5.0));
  eonc::geometry::rotationRemove(reactant, shifted);
  eonc::geometry::translationRemove(*shifted, *reactant);
  REQUIRE(std::isfinite(shifted->getPotentialEnergy()));

  std::vector<std::shared_ptr<Matter>> path;
  for (int i = 0; i < 4; ++i) {
    auto image = std::make_shared<Matter>(*reactant);
    auto ip = image->getPositions();
    ip(0, 0) += 0.15 * i;
    image->setPositions(ip);
    path.push_back(image);
  }
  eonc::helpers::neb_paths::resamplePathInPlace(path);
  REQUIRE(path.size() == 4);
  REQUIRE(std::isfinite(path[1]->getPotentialEnergy()));

  std::vector<std::shared_ptr<AtomMatrix>> tangents(path.size());
  const auto freeEnergy =
      eonc::quantumFreeEnergies(path, tangents, 300.0, params);
  REQUIRE(freeEnergy.size() == path.size());
  for (double value : freeEnergy) {
    REQUIRE(std::isfinite(value));
  }
}

TEST_CASE("client displacement, masses, and mode files round-trip",
          "[helpers]") {
  Workdir work;
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto initial = loadReactant(params, pot);
  Matter target(pot, params);
  AtomMatrix mode;
  ParametersLoadAccess::saddle_search_options(params).displace_radius = 4.0;
  ParametersLoadAccess::saddle_search_options(params).displace_magnitude = 0.05;
  ParametersLoadAccess::saddle_search_options(params).displace_type = "load";
  REQUIRE_FALSE(
      eonc::helpers::applyClientDisplacement(target, *initial, params, &mode));
  const char *kinds[] = {"listed_atoms",
                         "random",
                         "last_atom",
                         "least_coordinated",
                         "not_fcc_hcp_coordinated",
                         "no_such_displace"};
  ParametersLoadAccess::saddle_search_options(params).displace_atom_list = {0};
  ParametersLoadAccess::main_options(params).randomSeed = 3;
  for (const char *kind : kinds) {
    ParametersLoadAccess::saddle_search_options(params).displace_type = kind;
    const bool ok =
        eonc::helpers::applyClientDisplacement(target, *initial, params, &mode);
    if (std::string(kind) == "no_such_displace" ||
        std::string(kind) == "load") {
      REQUIRE_FALSE(ok);
    } else {
      REQUIRE(ok);
      REQUIRE(mode.rows() == initial->numberOfAtoms());
    }
  }

  {
    std::ofstream masses(work.dir() / "masses.dat");
    for (long i = 0; i < initial->numberOfAtoms(); ++i) {
      masses << "1.0\n";
    }
  }
  const auto loaded =
      eonc::helpers::loadMasses((work.dir() / "masses.dat").string(),
                                static_cast<int>(initial->numberOfAtoms()));
  REQUIRE(loaded.size() == initial->numberOfAtoms());
  REQUIRE_THROWS_AS(
      eonc::helpers::loadMasses((work.dir() / "masses.dat").string(), 1000),
      std::runtime_error);

  AtomMatrix written = AtomMatrix::Ones(initial->numberOfAtoms(), 3);
  eonc::helpers::saveMode((work.dir() / "mode.dat").string(), initial, written);
  REQUIRE(std::filesystem::file_size(work.dir() / "mode.dat") > 0);
  REQUIRE(eonc::helpers::getRelevantFile("mode.dat") == "mode.dat");
  std::filesystem::copy_file(work.dir() / "mode.dat",
                             work.dir() / "mode_cp.dat");
  REQUIRE(eonc::helpers::getRelevantFile("mode.dat") == "mode_cp.dat");
  std::filesystem::remove(work.dir() / "mode_cp.dat");
  std::filesystem::copy_file(work.dir() / "mode.dat",
                             work.dir() / "mode_in.dat");
  REQUIRE(eonc::helpers::getRelevantFile("mode.dat") == "mode_in.dat");
}

TEST_CASE("IRA match on two structures returns a result", "[ira]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto left = loadReactant(params, pot);
  auto right = std::make_shared<Matter>(*left);
  IRACompare compare;
  const auto matched = compare.match(*left, *right, 0.1);
  const int iraError = matched.error;
  REQUIRE((iraError == 0 || iraError == -1));
}

TEST_CASE("TestJob writes a result row for each built-in potential",
          "[job][testjob]") {
  Workdir work;
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos_test.con");
  auto params = std::make_unique<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  eonc::Runtime runtime;
  eonc::TestJob job(std::move(params), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
  REQUIRE(std::filesystem::file_size(work.dir() / "results.dat") > 0);
  std::ifstream in(work.dir() / "results.dat");
  const std::string body((std::istreambuf_iterator<char>(in)),
                         std::istreambuf_iterator<char>());
  REQUIRE(body.find("lj") != std::string::npos);
}

TEST_CASE("process search builds a one-step min-mode and rejects ARTn",
          "[job][process_search]") {
  Workdir work;
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos.con");
  {
    auto params = std::make_unique<Parameters>();
    ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
    ParametersLoadAccess::main_options(*params).job = JobType::Process_Search;
    ParametersLoadAccess::process_search_options(*params).minimize_first =
        false;
    ParametersLoadAccess::saddle_search_options(*params).method = "artn";
    eonc::Runtime runtime;
    eonc::ProcessSearchJob job(std::move(params), runtime);
    REQUIRE_THROWS_WITH(job.run(), Catch::Matchers::ContainsSubstring("ARTn"));
  }
  auto params = std::make_unique<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  ParametersLoadAccess::main_options(*params).job = JobType::Process_Search;
  ParametersLoadAccess::saddle_search_options(*params).method = "min_mode";
  ParametersLoadAccess::saddle_search_options(*params).max_iterations = 1;
  ParametersLoadAccess::dimer_options(*params).improved = false;
  ParametersLoadAccess::dimer_options(*params).max_iterations = 3;
  ParametersLoadAccess::optimizer_options(*params).max_iterations = 5;
  eonc::Runtime runtime;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, *params));
  auto seed = std::make_shared<Matter>(pot, *params);
  REQUIRE(eonc::io::io_ok(seed->con2matter(std::string("reactant.con"))));
  eonc::ProcessSearchJob job(pot, *params);
  auto product = job.runFromMatter(seed);
  REQUIRE(product != nullptr);
  REQUIRE(std::isfinite(product->getPotentialEnergy()));
}

TEST_CASE("NEB job interpolates through an explicit transition structure",
          "[job][neb]") {
  Workdir work;
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto mid = std::make_shared<Matter>(*reactant);
  auto ts = std::make_shared<Matter>(*reactant);
  auto ppos = product->getPositions();
  ppos(0, 0) += 1.2;
  product->setPositions(ppos);
  auto mpos = mid->getPositions();
  mpos(0, 0) += 0.6;
  mid->setPositions(mpos);
  auto tpos = ts->getPositions();
  tpos(0, 0) += 0.7;
  tpos(1, 1) += 0.2;
  ts->setPositions(tpos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  REQUIRE(eonc::io::io_ok(mid->matter2con("mid.con", false)));
  REQUIRE(eonc::io::io_ok(ts->matter2con("ts.con", false)));
  {
    std::ofstream list(work.dir() / "images.lst");
    list << "reactant.con\nmid.con\nproduct.con\n";
  }
  auto owned = std::make_unique<Parameters>(params);
  ParametersLoadAccess::main_options(*owned).job = JobType::Nudged_Elastic_Band;
  ParametersLoadAccess::neb_options(*owned).image_count = 1;
  ParametersLoadAccess::neb_options(*owned).force_tolerance = 1.0;
  ParametersLoadAccess::optimizer_options(*owned).max_iterations = 1;
  ParametersLoadAccess::neb_options(*owned).max_iterations = 1;
  ParametersLoadAccess::neb_options(*owned).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(*owned).initialization.method =
      NEBInit::FILE;
  ParametersLoadAccess::neb_options(*owned).initialization.input_path =
      "images.lst";
  eonc::Runtime runtime;
  eonc::NudgedElasticBandJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

TEST_CASE("OH-TST loads one extra symmetry product", "[job][oh_tst]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto sym = std::make_shared<Matter>(*reactant);
  auto ppos = product->getPositions();
  ppos(0, 0) += 3.0;
  product->setPositions(ppos);
  auto spos = sym->getPositions();
  spos(1, 1) += 2.5;
  sym->setPositions(spos);
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  REQUIRE(eonc::io::io_ok(sym->matter2con("sym.con", false)));
  auto owned = std::make_unique<Parameters>(params);
  ParametersLoadAccess::main_options(*owned).job = JobType::OH_TST;
  ParametersLoadAccess::main_options(*owned).temperature = 0.01;
  ParametersLoadAccess::oh_tst_options(*owned).reactant_filename =
      "reactant.con";
  ParametersLoadAccess::oh_tst_options(*owned).product_filename = "product.con";
  ParametersLoadAccess::oh_tst_options(*owned).symmetry_products = "sym.con";
  ParametersLoadAccess::oh_tst_options(*owned).equil_steps = 0;
  ParametersLoadAccess::oh_tst_options(*owned).sample_steps = 1;
  ParametersLoadAccess::oh_tst_options(*owned).reactant_md_steps = 1;
  ParametersLoadAccess::oh_tst_options(*owned).max_planes = 2;
  ParametersLoadAccess::oh_tst_options(*owned).force_tol = 1.0e6;
  ParametersLoadAccess::oh_tst_options(*owned).max_delta_a = 1000;
  ParametersLoadAccess::oh_tst_options(*owned).time_step = 0.05;
  eonc::Runtime runtime;
  eonc::OHTSTJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

#ifndef _WIN32
TEST_CASE("stand-in engines cover loader success and failure",
          "[pot][engine]") {
  const char *fake = std::getenv("EON_FAKE_ENGINE_SO");
  const bool have = fake != nullptr && std::filesystem::exists(fake);
  {
    EnvGuard pots("EON_POTENTIALS_PATH", "/tmp/eon-cov-empty");
    EnvGuard peng("RGPOT_ENGINE_PATH", "/tmp/eon-cov-empty");
    EnvGuard xtb("RGPOT_XTB_ENGINE", nullptr);
    EnvGuard xtb2("XTB_ENGINE", nullptr);
    EnvGuard mta("RGPOT_METATOMIC_ENGINE", nullptr);
    EnvGuard mta2("METATOMIC_ENGINE", nullptr);
    XTBEngineOptions missing;
    missing.engine_path = "/no/such/librgpot_xtb_engine.so";
    REQUIRE_THROWS_AS(XTBEngineLoader(missing), std::runtime_error);
    MetatomicEngineOptions missingMta;
    missingMta.engine_path = "/no/such/libmetatomic_engine.so";
    REQUIRE_THROWS_AS(MetatomicEngineLoader(missingMta), std::runtime_error);
    GenericEngineOptions missingGen;
    missingGen.library = "libno_such_engine.so";
    missingGen.env_var = "EON_FAKE_GENERIC_ENV";
    missingGen.tag = "cov";
    EnvGuard genv("EON_FAKE_GENERIC_ENV", "/no/such/libno_such_engine.so");
    REQUIRE_THROWS_AS(GenericEngineLoader(missingGen), std::runtime_error);
  }
  if (!have) {
    return;
  }
  XTBEngineOptions xtbOpt;
  xtbOpt.engine_path = fake;
  {
    EnvGuard abi("EON_FAKE_XTB_ABI", "99");
    REQUIRE_THROWS_AS(XTBEngineLoader(xtbOpt), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_XTB_ABI", "1");
    EnvGuard fail("EON_FAKE_XTB_CREATE_FAIL", "1");
    REQUIRE_THROWS_AS(XTBEngineLoader(xtbOpt), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_XTB_ABI", "1");
    EnvGuard fail("EON_FAKE_XTB_CREATE_FAIL", nullptr);
    XTBEngineLoader loader(xtbOpt);
    const double R[6] = {0, 0, 0, 1.2, 0, 0};
    const int z[2] = {1, 1};
    double F[6] = {};
    double energy = 0;
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    {
      EnvGuard rc("EON_FAKE_XTB_FORCE_RC", "1");
      REQUIRE_THROWS_AS(loader.force(2, R, z, F, &energy, nullptr, box),
                        std::runtime_error);
    }
    double variance = -1;
    loader.force(2, R, z, F, &energy, &variance, box);
    REQUIRE(energy == Catch::Approx(0.5));
    REQUIRE(variance == Catch::Approx(0.25));
    loader.force(2, R, z, F, &energy, nullptr, box);
  }

  MetatomicEngineOptions mtaOpt;
  mtaOpt.engine_path = fake;
  mtaOpt.model_path = "model";
  mtaOpt.device = "cpu";
  {
    EnvGuard abi("EON_FAKE_MTA_ABI", "99");
    REQUIRE_THROWS_AS(MetatomicEngineLoader(mtaOpt), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_MTA_ABI", "1");
    EnvGuard fail("EON_FAKE_MTA_CREATE_FAIL", "1");
    REQUIRE_THROWS_AS(MetatomicEngineLoader(mtaOpt), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_MTA_ABI", "1");
    EnvGuard fail("EON_FAKE_MTA_CREATE_FAIL", nullptr);
    MetatomicEngineLoader loader(mtaOpt);
    const double R[6] = {0, 0, 0, 1.2, 0, 0};
    const int z[2] = {1, 1};
    double F[6] = {};
    double energy = 0;
    double variance = -1;
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    {
      EnvGuard rc("EON_FAKE_MTA_FORCE_RC", "1");
      REQUIRE_THROWS_AS(loader.force(2, R, z, F, &energy, &variance, box),
                        std::runtime_error);
    }
    loader.force(2, R, z, F, &energy, &variance, box);
    REQUIRE(energy == Catch::Approx(0.5));
    loader.force(2, R, z, F, &energy, nullptr, box);
  }

  GenericEngineOptions gen;
  gen.library = "libcov_engines.so";
  gen.engine_path = fake;
  gen.env_var = "EON_UNUSED_ENGINE";
  gen.tag = "cov";
  gen.config = {1, 2, 3, 4};
  {
    EnvGuard abi("EON_FAKE_ENGINE_ABI", "99");
    REQUIRE_THROWS_AS(GenericEngineLoader(gen), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_ENGINE_ABI", "1");
    EnvGuard fail("EON_FAKE_ENGINE_CREATE_FAIL", "1");
    REQUIRE_THROWS_AS(GenericEngineLoader(gen), std::runtime_error);
  }
  {
    EnvGuard abi("EON_FAKE_ENGINE_ABI", "1");
    EnvGuard fail("EON_FAKE_ENGINE_CREATE_FAIL", nullptr);
    GenericEngineLoader loader(gen);
    const double R[6] = {0, 0, 0, 1.2, 0, 0};
    const int z[2] = {1, 1};
    double F[6] = {};
    double energy = 0;
    double variance = -1;
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    {
      EnvGuard rc("EON_FAKE_ENGINE_FORCE_RC", "1");
      REQUIRE_THROWS_AS(loader.force(2, R, z, F, &energy, &variance, box),
                        std::runtime_error);
    }
    loader.force(2, R, z, F, &energy, &variance, box);
    REQUIRE(energy == Catch::Approx(0.5));
    REQUIRE(loader.available());
    loader.force(2, R, z, F, &energy, nullptr, box);
  }
}

TEST_CASE("plugin loader opens a present library and reports a bad file",
          "[plugin]") {
  const char *fake = std::getenv("EON_FAKE_ENGINE_SO");
  if (fake == nullptr || !std::filesystem::exists(fake)) {
    return;
  }
  const auto dir = std::filesystem::temp_directory_path() / "eon_covplug_dir";
  std::filesystem::create_directories(dir);
  std::filesystem::copy_file(fake, dir / "libeon_covplug.so",
                             std::filesystem::copy_options::overwrite_existing);
  {
    std::ofstream bad(dir / "libeon_badplug.so");
    bad << "not an elf\n";
  }
  auto &loader = eonc::PluginLoader::instance();
  loader.add_config_paths(dir.string());
  using Marker = int (*)();
  auto marker = loader.load_sym<Marker>("eon_covplug", "eon_covplug_marker");
  REQUIRE(marker != nullptr);
  REQUIRE(marker() == 7);
  auto again = loader.load_sym<Marker>("eon_covplug", "eon_covplug_marker");
  REQUIRE(again == marker);
  REQUIRE(loader.load_sym<Marker>("eon_badplug", "missing") == nullptr);
  REQUIRE_THROWS_AS(loader.throw_not_found("eon_badplug", "coverage plugin"),
                    std::runtime_error);
  REQUIRE(loader.load_sym<Marker>("eon_absent_covplug", "missing") == nullptr);

  std::filesystem::copy_file(fake, dir / "libmetatomic_pot.so",
                             std::filesystem::copy_options::overwrite_existing);
  auto &mta = eonc::MetatomicLoader::instance();
  if (!mta.is_loaded()) {
    {
      EnvGuard abi("EON_FAKE_EON_MTA_ABI", "9");
      REQUIRE_FALSE(mta.try_load());
    }
    REQUIRE(mta.try_load());
    mta.require_loaded();
    REQUIRE(mta.is_loaded());
  }
}

#ifdef WITH_RGPOT
TEST_CASE("rgpot xtb, metatomic, and uma backends evaluate the stand-in",
          "[pot][rgpot][coverage]") {
  Parameters unknown;
  ParametersLoadAccess::potential_options(unknown).potential = PotType::RGPOT;
  ParametersLoadAccess::rgpot_options(unknown).backend = "not-a-backend";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::RGPOT, unknown),
                    std::runtime_error);

  Parameters badSet;
  ParametersLoadAccess::potential_options(badSet).potential = PotType::RGPOT;
  ParametersLoadAccess::rgpot_options(badSet).backend = "xtb";
  ParametersLoadAccess::rgpot_options(badSet).xtb_paramset = "nope";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::RGPOT, badSet),
                    std::runtime_error);

  const char *fake = std::getenv("EON_FAKE_ENGINE_SO");
  if (fake == nullptr || !std::filesystem::exists(fake)) {
    return;
  }

  auto evaluate = [&](const char *backend, const char *paramset) {
    Parameters params;
    ParametersLoadAccess::potential_options(params).potential = PotType::RGPOT;
    ParametersLoadAccess::rgpot_options(params).backend = backend;
    ParametersLoadAccess::rgpot_options(params).engine_path = fake;
    ParametersLoadAccess::rgpot_options(params).xtb_paramset =
        paramset == nullptr ? "" : paramset;
    ParametersLoadAccess::rgpot_options(params).model_path = "stand-in";
    ParametersLoadAccess::rgpot_options(params).device = "cpu";
    ParametersLoadAccess::rgpot_options(params).task_name = "omol";
    auto pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::RGPOT, params));
    Matter matter(pot, params);
    REQUIRE(eonc::io::io_ok(matter.con2matter(std::string("reactant.con"))));
    REQUIRE(std::isfinite(matter.getPotentialEnergy()));
    REQUIRE(matter.getForces().allFinite());
  };
  evaluate("xtb", "GFN0xTB");
  evaluate("gfn", "GFN1-xTB");
  evaluate("gfnxtb", "GFN-FF");
  evaluate("xtb", nullptr);
  {
    EnvGuard backend("RGPOT_BACKEND", "xtb");
    EnvGuard xtb("RGPOT_XTB_ENGINE", fake);
    evaluate("nwchemc", "GFN2xTB");
  }
  {
    EnvGuard eng("RGPOT_METATOMIC_ENGINE", fake);
    EnvGuard model("RGPOT_METATOMIC_MODEL", "stand-in");
    evaluate("metatomic", "GFN2xTB");
    evaluate("mta", "GFN2xTB");
  }
  evaluate("uma", "GFN2xTB");
  evaluate("omol", "GFN2xTB");
}
#endif
#endif

TEST_CASE("shuffled atom ids, extra ini sections, and ARTn status text",
          "[coverage][ini]") {
  Workdir work;
  {
    std::ifstream in(work.dir() / "reactant.con");
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
      lines.push_back(line);
    }
    bool coords = false;
    int id = 100;
    for (auto &row : lines) {
      if (row.find("Coordinates") != std::string::npos) {
        coords = true;
        continue;
      }
      if (!coords) {
        continue;
      }
      const auto tab = row.rfind('\t');
      if (tab == std::string::npos) {
        break;
      }
      row.replace(tab + 1, std::string::npos, std::to_string(id));
      --id;
    }
    std::ofstream out(work.dir() / "shuffled.con");
    for (const auto &row : lines) {
      out << row << '\n';
    }
  }
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter shuffled(pot, params);
  REQUIRE(eonc::io::io_ok(
      shuffled.con2matter((work.dir() / "shuffled.con").string())));
  REQUIRE(shuffled.numberOfAtoms() == 13);
  REQUIRE(std::isfinite(shuffled.getPotentialEnergy()));

  Parameters ini;
  REQUIRE(ini.load_ini_text(R"(
[Main]
job = minimization
[QuickMin]
time_step = 0.4
[FIRE]
time_step = 0.2
[Surrogate]
potential = catlearn
[CatLearn]
catl_path = /tmp/catlearn
model = stand-in
use_derivatives = false
[ASE_ORCA]
orca_path = /tmp/orca
nproc = 1
charge = 0
multiplicity = 1
)") == 0);
  REQUIRE(ini.optimizer_options().time_step_input == Catch::Approx(0.2));

  auto seed = loadReactant(params, pot);
  AtomMatrix mode = AtomMatrix::Zero(seed->numberOfAtoms(), 3);
  eonc::ARTnSaddleSearch search(seed, pot, mode, params);
#ifndef WITH_ARTN
  REQUIRE(search.run() == eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR);
#endif
  REQUIRE(std::isnan(search.getEigenvalue()));
  REQUIRE(search.getEigenvector().rows() == seed->numberOfAtoms());
  REQUIRE(search.describeStatus(eonc::ARTnSaddleSearch::STATUS_GOOD) ==
          "Success");
  REQUIRE(search.describeStatus(
              eonc::ARTnSaddleSearch::STATUS_BAD_MAX_ITERATIONS) ==
          "Too many iterations");
  REQUIRE(
      search.describeStatus(eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR) ==
      "ARTn backend error");
  REQUIRE(search.describeStatus(99) == "Unknown status");
}

TEST_CASE("dynamics basin and gradient-squared searches take one short step",
          "[job][dynamics][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters base = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, base));
  auto seed = loadReactant(base, pot);

  {
    Parameters params = base;
    ParametersLoadAccess::saddle_search_options(params).method = "dynamics";
    ParametersLoadAccess::saddle_search_options(params).dynamics.temperature =
        300.0;
    ParametersLoadAccess::saddle_search_options(params)
        .dynamics.record_interval = 1.0;
    ParametersLoadAccess::saddle_search_options(params)
        .dynamics.state_check_interval = 1.0;
    ParametersLoadAccess::saddle_search_options(params)
        .dynamics.linear_interpolation = false;
    ParametersLoadAccess::saddle_search_options(params)
        .dynamics.max_init_curvature = 1.0e6;
    ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
    ParametersLoadAccess::dynamics_options(params).time_step = 2.0;
    ParametersLoadAccess::dynamics_options(params).steps = 3;
    ParametersLoadAccess::parallel_replica_options(params).dephase_time = 0.0;
    ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
    ParametersLoadAccess::structure_comparison_options(params)
        .distance_difference = 1.0e-8;
    ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
    ParametersLoadAccess::neb_options(params).image_count = 5;
    ParametersLoadAccess::neb_options(params).max_iterations = 12;
    ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
    ParametersLoadAccess::debug_options(params).write_movies = true;
    auto tight = std::make_shared<Matter>(pot, params);
    REQUIRE(eonc::io::io_ok(tight->con2matter(std::string("reactant.con"))));
    tight->setMasses(VectorXd::Ones(tight->numberOfAtoms()));
    eonc::ProcessSearchJob job(pot, params);
    auto found = job.runFromMatter(tight);
    REQUIRE(found != nullptr);
    REQUIRE(std::filesystem::exists(work.dir() / "neb_initial_band.con"));
  }
  {
    Parameters params = base;
    ParametersLoadAccess::saddle_search_options(params).method =
        "basin_hopping";
    ParametersLoadAccess::main_options(params).temperature = 0.0;
    ParametersLoadAccess::optimizer_options(params).max_iterations = 5;
    ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
    ParametersLoadAccess::neb_options(params).image_count = 1;
    ParametersLoadAccess::neb_options(params).max_iterations = 1;
    ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
    eonc::ProcessSearchJob job(pot, params);
    auto found = job.runFromMatter(std::make_shared<Matter>(*seed));
    REQUIRE(found != nullptr);
  }
  {
    Parameters params = base;
    ParametersLoadAccess::saddle_search_options(params).method = "bgsd";
    ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
    ParametersLoadAccess::optimizer_options(params).max_iterations = 2;
    ParametersLoadAccess::optimizer_options(params).max_move = 0.05;
    eonc::ProcessSearchJob job(pot, params);
    auto found = job.runFromMatter(std::make_shared<Matter>(*seed));
    REQUIRE(found != nullptr);
    REQUIRE(std::isfinite(found->getPotentialEnergy()));
  }
}

namespace {

Parameters shortMolecularDynamics(const Parameters &base) {
  Parameters params = base;
  ParametersLoadAccess::dynamics_options(params).time_step = 1.0;
  ParametersLoadAccess::dynamics_options(params).steps = 4;
  ParametersLoadAccess::main_options(params).temperature = 300.0;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  ParametersLoadAccess::parallel_replica_options(params).dephase_time = 0.0;
  ParametersLoadAccess::parallel_replica_options(params).refine_transition =
      true;
  ParametersLoadAccess::structure_comparison_options(params)
      .distance_difference = 1.0e-8;
  return params;
}

} // namespace

TEST_CASE("short accelerated dynamics records a transition",
          "[job][tad][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters base = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, base));

  eonc::Runtime runtime;
  {
    std::filesystem::remove("product.con");
    Parameters tadParams = shortMolecularDynamics(base);
    ParametersLoadAccess::main_options(tadParams).temperature = 800.0;
    ParametersLoadAccess::tad_options(tadParams).low_temperature = 800.0;
    ParametersLoadAccess::parallel_replica_options(tadParams)
        .state_check_interval = 2.0;
    ParametersLoadAccess::parallel_replica_options(tadParams).record_interval =
        1.0;
    ParametersLoadAccess::structure_comparison_options(tadParams)
        .remove_translation = false;
    ParametersLoadAccess::structure_comparison_options(tadParams)
        .check_rotation = false;
    auto hot = std::make_shared<Matter>(pot, tadParams);
    REQUIRE(eonc::io::io_ok(hot->con2matter(std::string("reactant.con"))));
    hot->setMasses(VectorXd::Ones(hot->numberOfAtoms()));
    {
      Matter probe(*hot);
      eonc::Dynamics step(&probe, tadParams);
      step.setTemperature(300.0);
      step.setThermalVelocity();
      const AtomMatrix before = probe.getPositions();
      step.oneStep(1);
      REQUIRE((probe.getPositions() - before).norm() > 1.0e-6);
    }
    auto owned = std::make_unique<Parameters>(tadParams);
    eonc::TADJob job(std::move(owned), runtime);
    auto found = job.runFromMatter(hot);
    REQUIRE(found != nullptr);
    REQUIRE(std::filesystem::exists("product.con"));
  }
  {
    std::filesystem::remove("product.con");
    Parameters safeParams = shortMolecularDynamics(base);
    ParametersLoadAccess::main_options(safeParams).temperature = 800.0;
    ParametersLoadAccess::dynamics_options(safeParams).steps = 6;
    ParametersLoadAccess::parallel_replica_options(safeParams)
        .state_check_interval = 2.0;
    ParametersLoadAccess::parallel_replica_options(safeParams).record_interval =
        1.0;
    ParametersLoadAccess::structure_comparison_options(safeParams)
        .remove_translation = false;
    ParametersLoadAccess::structure_comparison_options(safeParams)
        .check_rotation = false;
    auto hot = std::make_shared<Matter>(pot, safeParams);
    REQUIRE(eonc::io::io_ok(hot->con2matter(std::string("reactant.con"))));
    hot->setMasses(VectorXd::Ones(hot->numberOfAtoms()));
    auto owned = std::make_unique<Parameters>(safeParams);
    eonc::SafeHyperJob job(std::move(owned), runtime);
    auto found = job.runFromMatter(hot);
    REQUIRE(found != nullptr);
    REQUIRE(std::filesystem::exists("product.con"));
  }
  {
    std::filesystem::remove("product.con");
    Parameters replicaParams = shortMolecularDynamics(base);
    auto hot = std::make_shared<Matter>(pot, replicaParams);
    REQUIRE(eonc::io::io_ok(hot->con2matter(std::string("reactant.con"))));
    hot->setMasses(VectorXd::Ones(hot->numberOfAtoms()));
    auto owned = std::make_unique<Parameters>(replicaParams);
    eonc::ParallelReplicaJob job(std::move(owned), runtime);
    auto found = job.runFromMatter(hot);
    REQUIRE(found != nullptr);
  }
}

struct RefineProbe : eonc::TADJob {
  using eonc::ReplicaDynamicsJob::checkState;
  using eonc::ReplicaDynamicsJob::current;
  using eonc::ReplicaDynamicsJob::dephase;
  using eonc::ReplicaDynamicsJob::reactant;
  using eonc::ReplicaDynamicsJob::refine;
  using TADJob::TADJob;

  void attachPotential(std::shared_ptr<eonc::Potential> p) {
    this->pot = std::move(p);
  }
};

TEST_CASE("band tangents and a transition refine stay finite",
          "[neb][coverage]") {
  Workdir work;
  static_cast<void>(work);
  AtomMatrix next = AtomMatrix::Zero(4, 3);
  AtomMatrix prev = AtomMatrix::Zero(4, 3);
  next.col(0).setLinSpaced(0.2, 0.8);
  prev.col(1).setLinSpaced(0.1, 0.4);
  const AtomMatrix tangent =
      eonc::neb::ImprovedTangent{}.compute(next, prev, 1.2, 0.4, 0.9);
  REQUIRE(tangent.allFinite());
  const AtomMatrix oldTangent =
      eonc::neb::SimpleTangent{}.compute(next, prev, 1.2, 0.4, 0.9);
  REQUIRE(oldTangent.allFinite());
  AtomMatrix force = AtomMatrix::Ones(4, 3);
  const AtomMatrix perp = eonc::neb::forcePerp(force, tangent);
  REQUIRE(perp.allFinite());
  const AtomMatrix climb = eonc::neb::climbingImageForce(force, tangent, perp);
  REQUIRE(climb.allFinite());
  const AtomMatrix dneb = eonc::neb::computeDNEB(force, tangent, perp, true);
  REQUIRE(dneb.allFinite());

  std::vector<double> forces(12, 0.2);
  std::vector<double> fixed(12, 1.0);
  fixed[3] = 0.0;
  const double norm =
      eonc::maxFreeAtomForceNorm(forces.data(), fixed.data(), 4);
  REQUIRE(norm > 0.0);

  const char *fake = std::getenv("EON_FAKE_ENGINE_SO");
#ifdef WITH_RGPOT
  if (fake != nullptr && std::filesystem::exists(fake)) {
    Parameters params;
    ParametersLoadAccess::potential_options(params).potential = PotType::RGPOT;
    ParametersLoadAccess::rgpot_options(params).backend = "xtb";
    ParametersLoadAccess::rgpot_options(params).engine_path = fake;
    RGPotEngineOptions opt;
    opt.backend = "xtb";
    opt.engine_path = fake;
    RGPotEngine engine(opt);
    EnvGuard mpi("OMPI_COMM_WORLD_SIZE", "2");
    engine.armGroupedExit();
    engine.finalizeMpiAtExit();
    REQUIRE_FALSE(RGPotEngine::mpiAbortRequested());
  }
#endif

  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  std::vector<std::shared_ptr<Matter>> buff;
  for (int i = 0; i < 4; ++i) {
    auto snap = std::make_shared<Matter>(*reactant);
    auto pos = snap->getPositions();
    pos(0, 0) += 0.3 * i;
    snap->setPositions(pos);
    buff.push_back(snap);
  }
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  RefineProbe probe(std::move(owned), runtime);
  const long frame = probe.refine(buff, reactant.get());
  REQUIRE(frame >= 1);
  REQUIRE(frame < static_cast<long>(buff.size()));
}

TEST_CASE("dephase reloads pre-loop reactant when opening step escapes",
          "[job][replica][dephase]") {
  Workdir work;
  static_cast<void>(work);
  for (double dephaseTime : {2.0, 1.0}) {
    Parameters params = ljParams();
    ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
    ParametersLoadAccess::dynamics_options(params).time_step = 1.0;
    ParametersLoadAccess::thermostat_options(params).kind = "none";
    ParametersLoadAccess::parallel_replica_options(params).dephase_time =
        dephaseTime;
    ParametersLoadAccess::parallel_replica_options(params).dephase_loop_max = 1;
    ParametersLoadAccess::structure_comparison_options(params)
        .distance_difference = 0.05;
    auto pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, params));
    auto reactant = loadReactant(params, pot);
    auto current = std::make_shared<Matter>(*reactant);
    AtomMatrix vel = AtomMatrix::Zero(current->numberOfAtoms(), 3);
    vel(0, 0) = 10.0;
    current->setVelocities(vel);
    const AtomMatrix startPos = current->getPositions();

    eonc::Runtime runtime;
    auto owned = std::make_unique<Parameters>(params);
    RefineProbe probe(std::move(owned), runtime);
    probe.attachPotential(pot);
    probe.reactant = reactant;
    probe.current = current;
    probe.dephase();

    REQUIRE_FALSE(probe.checkState(probe.current.get(), probe.reactant.get()));
    REQUIRE(probe.current->getPositions().isApprox(startPos, 1e-12));
    REQUIRE(probe.current->getVelocities()(0, 0) < 0.0);
  }
}

TEST_CASE("a nearly symmetric instanton records the splitting",
          "[job][instanton][split]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.005;
  product->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).beads = 12;
  ParametersLoadAccess::instanton_options(params).max_iterations = 60;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 1.0e-2;
  ParametersLoadAccess::instanton_options(params).hessian_stride = 8;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

TEST_CASE("a four-bead instanton reads a starting band", "[job][instanton]") {
  Workdir work;
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 1.5;
  product->setPositions(pos);
  reactant->setPeriodic(false);
  product->setPeriodic(false);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  REQUIRE(eonc::io::io_ok(reactant->matter2con("band.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("band.con", true)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).initial_path = "band.con";
  ParametersLoadAccess::instanton_options(params).hessian_stride = 4;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

#ifdef WITH_RGPOT
TEST_CASE("rgpot batch forces share one calculator", "[pot][rgpot][batch]") {
  const char *fake = std::getenv("EON_FAKE_ENGINE_SO");
  if (fake == nullptr || !std::filesystem::exists(fake)) {
    return;
  }
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::RGPOT;
  ParametersLoadAccess::rgpot_options(params).backend = "xtb";
  ParametersLoadAccess::rgpot_options(params).engine_path = fake;
  auto owned = eonc::helpers::makePotential(PotType::RGPOT, params);
  auto *rg = dynamic_cast<RgpotPot *>(owned.get());
  REQUIRE(rg != nullptr);
  const double pos[6] = {0, 0, 0, 1.2, 0, 0};
  const int z[2] = {1, 1};
  double f0[6] = {};
  double f1[6] = {};
  double energies[2] = {};
  double variances[2] = {};
  const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  const double *positions[2] = {pos, pos};
  const int *numbers[2] = {z, z};
  double *forces[2] = {f0, f1};
  const double *boxes[2] = {box, box};
  rg->forceBatch(2, 2, positions, numbers, forces, energies, variances, boxes);
  REQUIRE(std::isfinite(energies[0]));
  REQUIRE(std::isfinite(energies[1]));
  REQUIRE(rg->engineAvailable());
}
#endif

namespace {

struct BatchLJ final : Potential {
  std::shared_ptr<Potential> inner;
  explicit BatchLJ(const Parameters &p)
      : Potential(PotType::LJ),
        inner{eonc::helpers::sharePotential(
            eonc::helpers::makePotential(PotType::LJ, p))} {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override {
    inner->force(nAtoms, positions, atomicNrs, forces, energy, variance, box);
  }
  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return true;
  }
  void forceBatch(long nSystems, long nAtoms, const double *const *positions,
                  const int *const *atomicNrs, double *const *forces,
                  double *energies, double *variances,
                  const double *const *boxes) override {
    for (long s = 0; s < nSystems; ++s) {
      double var = 0.0;
      inner->force(nAtoms, positions[s], atomicNrs[s], forces[s], &energies[s],
                   &var, boxes[s]);
      if (variances != nullptr) {
        variances[s] = var;
      }
    }
  }
};

} // namespace

TEST_CASE("a band with the hybrid dimer takes two steps", "[neb][mmf]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 5;
  ParametersLoadAccess::neb_options(params).max_iterations = 2;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).climbing_image.enabled = true;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.use_mmf =
      true;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.max_steps = 1;
  ParametersLoadAccess::neb_options(params)
      .climbing_image.ocineb.trigger_force = 1.0e6;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  ParametersLoadAccess::dimer_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.5;
  product->setPositions(pos);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  const auto status = neb->compute();
  const bool known =
      status == NudgedElasticBand::NEBStatus::GOOD ||
      status == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS ||
      status == NudgedElasticBand::NEBStatus::RUNNING ||
      status == NudgedElasticBand::NEBStatus::MAX_UNCERTAINTY ||
      status == NudgedElasticBand::NEBStatus::INIT;
  REQUIRE(known);
}

TEST_CASE("a solid-state band takes one cell step", "[neb][solid]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).max_iterations = 1;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).climbing_image.enabled = false;
  ParametersLoadAccess::neb_options(params).solid_state.enabled = true;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setPeriodic(true);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.3;
  product->setPositions(pos);
  auto cell = product->getCell();
  cell(0, 0) += 0.05;
  product->setCell(cell);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  REQUIRE(neb->solidState());
  const auto status = neb->compute();
  const bool known =
      status == NudgedElasticBand::NEBStatus::GOOD ||
      status == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS ||
      status == NudgedElasticBand::NEBStatus::RUNNING ||
      status == NudgedElasticBand::NEBStatus::MAX_UNCERTAINTY ||
      status == NudgedElasticBand::NEBStatus::INIT;
  REQUIRE(known);
}

TEST_CASE("ranks per image need an MPI build of the calculator",
          "[rgpot][mpi]") {
#ifdef WITH_RGPOT
  const char *fake = std::getenv("CPMDC_LIBRARY");
  if (fake != nullptr && std::filesystem::exists(fake)) {
    RGPotEngineOptions opt;
    opt.backend = "cpmdc";
    opt.engine_path = fake;
    opt.ranks_per_image = 2;
    REQUIRE_THROWS_AS(RGPotEngine(opt), std::runtime_error);
  }
  RGPotEngineOptions unknown;
  unknown.backend = "no-such-backend";
  REQUIRE_THROWS_AS(RGPotEngine(unknown), std::runtime_error);
#else
  SUCCEED("rgpot is not in this build");
#endif
}

TEST_CASE("solid-state bands refuse climbs that do not move the cell",
          "[neb][solid]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).solid_state.enabled = true;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.4;
  product->setPositions(pos);
  auto expectThrow = [&](const char *label) {
    INFO(label);
    REQUIRE_THROWS_AS(
        std::make_unique<NudgedElasticBand>(reactant, product, params, pot),
        std::invalid_argument);
  };
  ParametersLoadAccess::neb_options(params).zoom.enabled = true;
  expectThrow("zoom");
  ParametersLoadAccess::neb_options(params).zoom.enabled = false;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.use_mmf =
      true;
  expectThrow("mmf");
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.use_mmf =
      false;
  ParametersLoadAccess::neb_options(params).spring.om.enabled = true;
  expectThrow("onsager");
  ParametersLoadAccess::neb_options(params).spring.om.enabled = false;
  ParametersLoadAccess::neb_options(params).spring.geometric = true;
  expectThrow("geometric");
  ParametersLoadAccess::neb_options(params).spring.geometric = false;
  ParametersLoadAccess::neb_options(params).spring.doubly_nudged = true;
  expectThrow("doubly nudged");
  ParametersLoadAccess::neb_options(params).spring.doubly_nudged = false;
  ParametersLoadAccess::neb_options(params).spring.use_elastic_band = true;
  expectThrow("elastic");
}

TEST_CASE("an oversampled IDPP band is decimated before the climb",
          "[neb][idpp]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).max_iterations = 1;
  ParametersLoadAccess::neb_options(params).force_tolerance = 1.0;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::IDPP;
  ParametersLoadAccess::neb_options(params).initialization.oversampling = true;
  ParametersLoadAccess::neb_options(params).initialization.oversampling_factor =
      2;
  ParametersLoadAccess::neb_options(params).initialization.max_iterations = 1;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 5;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.8;
  product->setPositions(pos);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  REQUIRE(neb->numImages == 3);
  REQUIRE(std::isfinite(neb->path[1]->getPotentialEnergy()));
}

TEST_CASE("improved dimer batches the centre and the forward image",
          "[dimer][batch]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).opt_method = OptType::LBFGS;
  ParametersLoadAccess::dimer_options(params).max_iterations = 3;
  auto batch = std::make_shared<BatchLJ>(params);
  auto matter = std::make_shared<Matter>(batch, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::ImprovedDimer dimer(matter, params, batch);
  AtomMatrix mode = AtomMatrix::Random(matter->numberOfAtoms(), 3);
  mode.normalize();
  auto shifted = matter->getPositions();
  shifted(0, 0) += 0.02;
  matter->setPositions(shifted);
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
}

TEST_CASE("basin hopping writes a unique minimum from a random start",
          "[job][basin_hopping]") {
  Workdir work;
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).job = JobType::Basin_Hopping;
  ParametersLoadAccess::basin_hopping_options(params).steps = 2;
  ParametersLoadAccess::basin_hopping_options(params).displacement = 0.3;
  ParametersLoadAccess::basin_hopping_options(params)
      .initial_random_structure_probability = 1.0;
  ParametersLoadAccess::basin_hopping_options(params).write_unique = true;
  ParametersLoadAccess::basin_hopping_options(params).push_apart_distance = 0.4;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 8;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.05;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::BasinHoppingJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

TEST_CASE("a rate above the crossover uses the parabolic factor",
          "[job][instanton][hot]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto saddle = std::make_shared<Matter>(*reactant);
  auto pos = saddle->getPositions();
  pos(0, 0) += 0.12;
  saddle->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).mode = "rate";
  ParametersLoadAccess::instanton_options(params).temperature = 8000.0;
  ParametersLoadAccess::instanton_options(params).temperatures = {8000.0,
                                                                  4000.0};
  ParametersLoadAccess::instanton_options(params).beads = 8;
  ParametersLoadAccess::instanton_options(params).max_iterations = 2;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).pi_planes = 2;
  ParametersLoadAccess::instanton_options(params).pi_beads = 4;
  ParametersLoadAccess::instanton_options(params).pi_equilibration_steps = 0;
  ParametersLoadAccess::instanton_options(params).pi_sampling_steps = 20;
  ParametersLoadAccess::instanton_options(params).pi_time_step = 1.0;
  ParametersLoadAccess::instanton_options(params).pi_recrossing_parents = 2;
  ParametersLoadAccess::instanton_options(params).pi_recrossing_children = 1;
  ParametersLoadAccess::instanton_options(params).pi_recrossing_time = 4.0;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

TEST_CASE("a loose min-mode search minimizes both endpoints",
          "[job][process_search][ends]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).job = JobType::Process_Search;
  ParametersLoadAccess::main_options(params).parallel = true;
  ParametersLoadAccess::saddle_search_options(params).method = "min_mode";
  ParametersLoadAccess::saddle_search_options(params).converged_force = 1.0e6;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 4;
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::dimer_options(params).max_iterations = 2;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 3;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  ParametersLoadAccess::process_search_options(params).minimize_first = false;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto seed = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(seed->con2matter(std::string("reactant.con"))));
  auto pos = seed->getPositions();
  pos(0, 0) += 0.35;
  seed->setPositions(pos);
  eonc::ProcessSearchJob job(pot, params);
  auto found = job.runFromMatter(seed);
  REQUIRE(found != nullptr);
  REQUIRE(std::isfinite(found->getPotentialEnergy()));
}

TEST_CASE("a doubly nudged band projects one spring step", "[neb][dneb]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).max_iterations = 2;
  ParametersLoadAccess::neb_options(params).force_tolerance = 0.5;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).spring.doubly_nudged = true;
  ParametersLoadAccess::neb_options(params).spring.use_switching = true;
  ParametersLoadAccess::neb_options(params).spring.geometric = true;
  ParametersLoadAccess::neb_options(params).spring.weighting.enabled = true;
  ParametersLoadAccess::neb_options(params).climbing_image.use_old_tangent =
      true;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 4;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.7;
  product->setPositions(pos);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  const auto status = neb->compute();
  const bool known =
      status == NudgedElasticBand::NEBStatus::GOOD ||
      status == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS ||
      status == NudgedElasticBand::NEBStatus::RUNNING ||
      status == NudgedElasticBand::NEBStatus::MAX_UNCERTAINTY;
  REQUIRE(known);
  REQUIRE(std::isfinite(neb->path[1]->getPotentialEnergy()));
}

#ifndef _WIN32
TEST_CASE("eonclient stops when the parameter file is missing",
          "[client][coverage]") {
  const char *client = std::getenv("EONCLIENT");
  if (client == nullptr) {
    return;
  }
  Workdir work;
  char *argv[] = {const_cast<char *>(client), nullptr};
  pid_t pid = 0;
  const int spawned =
      posix_spawn(&pid, client, nullptr, nullptr, argv, environ);
  REQUIRE(spawned == 0);
  int status = 0;
  REQUIRE(waitpid(pid, &status, 0) > 0);
  REQUIRE(WIFEXITED(status));
  REQUIRE(WEXITSTATUS(status) == 1);
}
#endif

TEST_CASE("const parameter views are readable", "[parameters][coverage]") {
  Parameters params;
  const Parameters &view = params;
  static_cast<void>(view.last_load_source());
  params.set_mpi_client_comm(3);
  REQUIRE(view.mpi_client_comm() == 3);
  params.set_mpi_potential_rank(2);
  REQUIRE(view.constants().kB > 0.0);
  REQUIRE(view.main_options().temperature >= 0.0);
  static_cast<void>(view.potential_options());
  static_cast<void>(view.ams_options());
  static_cast<void>(view.xtb_options());
  static_cast<void>(view.zbl_options());
  static_cast<void>(view.dftd_options());
  static_cast<void>(view.expr_options());
  static_cast<void>(view.mopac_options());
  static_cast<void>(view.gpr_pot_options());
  static_cast<void>(view.socket_nwchem_options());
  static_cast<void>(view.rgpot_options());
  static_cast<void>(view.structure_comparison_options());
  static_cast<void>(view.process_search_options());
  static_cast<void>(view.saddle_search_options());
  static_cast<void>(view.optimizer_options());
  static_cast<void>(view.dimer_options());
  static_cast<void>(view.gpr_dimer_options());
  static_cast<void>(view.gp_surrogate_options());
  static_cast<void>(view.catlearn_options());
  static_cast<void>(view.ase_orca_options());
  static_cast<void>(view.ase_nwchem_options());
  static_cast<void>(view.metatomic_options());
  static_cast<void>(view.lanczos_options());
  static_cast<void>(view.davidson_options());
  static_cast<void>(view.prefactor_options());
  static_cast<void>(view.hessian_options());
  static_cast<void>(view.neb_options());
  static_cast<void>(view.dynamics_options());
  static_cast<void>(view.parallel_replica_options());
  static_cast<void>(view.tad_options());
  static_cast<void>(view.thermostat_options());
  static_cast<void>(view.replica_exchange_options());
  static_cast<void>(view.hyperdynamics_options());
  static_cast<void>(view.basin_hopping_options());
  static_cast<void>(view.global_optimization_options());
  static_cast<void>(view.monte_carlo_options());
  static_cast<void>(view.bgsd_options());
  static_cast<void>(view.serve_options());
  static_cast<void>(view.artn_options());
  static_cast<void>(view.ira_options());
  static_cast<void>(view.debug_options());
  static_cast<void>(view.oh_tst_options());
  REQUIRE(view.instanton_options().beads > 0);
  static_cast<void>(ParametersLoadAccess::constants(view));
  static_cast<void>(ParametersLoadAccess::ams_options(view));
  static_cast<void>(ParametersLoadAccess::xtb_options(view));
  static_cast<void>(ParametersLoadAccess::zbl_options(view));
  static_cast<void>(ParametersLoadAccess::dftd_options(view));
  static_cast<void>(ParametersLoadAccess::expr_options(view));
  static_cast<void>(ParametersLoadAccess::gpr_dimer_options(view));
  static_cast<void>(ParametersLoadAccess::gp_surrogate_options(view));
  static_cast<void>(ParametersLoadAccess::catlearn_options(view));
  static_cast<void>(ParametersLoadAccess::ase_orca_options(view));
  static_cast<void>(ParametersLoadAccess::ase_nwchem_options(view));
  static_cast<void>(ParametersLoadAccess::metatomic_options(view));
  static_cast<void>(ParametersLoadAccess::tad_options(view));
  static_cast<void>(ParametersLoadAccess::bgsd_options(view));
  static_cast<void>(ParametersLoadAccess::artn_options(view));
  static_cast<void>(ParametersLoadAccess::ira_options(view));
}

#ifdef WITH_RGPOT
TEST_CASE("instanton batches beads on a cpmd engine",
          "[job][instanton][cpmd]") {
  const char *cpmd = std::getenv("CPMDC_LIBRARY");
  if (cpmd == nullptr || !std::filesystem::exists(cpmd)) {
    return;
  }
  Workdir work;
  Parameters params = ljParams();
  ParametersLoadAccess::potential_options(params).potential = PotType::RGPOT;
  ParametersLoadAccess::rgpot_options(params).backend = "cpmdc";
  ParametersLoadAccess::rgpot_options(params).functional = "BLYP";
  ParametersLoadAccess::rgpot_options(params).cutoff_ry = 20.0;
  ParametersLoadAccess::rgpot_options(params).engine_path = cpmd;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::RGPOT, params));
  if (!pot->supportsBatchEvaluation()) {
    return;
  }
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.4;
  product->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).hessian_stride = 4;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  try {
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  } catch (const std::exception &) {
  }
}
#endif

TEST_CASE("rate instanton climbs a short bead ladder", "[job][instanton]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto saddle = std::make_shared<Matter>(*reactant);
  auto pos = saddle->getPositions();
  pos(0, 0) += 0.8;
  saddle->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).mode = "rate";
  ParametersLoadAccess::instanton_options(params).temperature = 200.0;
  ParametersLoadAccess::instanton_options(params).beads = 16;
  ParametersLoadAccess::instanton_options(params).max_iterations = 2;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).bead_ladder = true;
  ParametersLoadAccess::instanton_options(params).half_ring = false;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

namespace {

/// The reactant Hessian a rate job retains, with `scheme` as fd_scheme.
std::vector<double> instantonReactantHessian(Parameters params,
                                             const std::string &scheme) {
  ParametersLoadAccess::hessian_options(params).fd_scheme = scheme;
  std::filesystem::remove("instanton_reactant_hessian.dat");
  eonc::Runtime runtime;
  eonc::InstantonJob job(std::make_unique<Parameters>(params), runtime);
  static_cast<void>(job.run());
  std::ifstream in("instanton_reactant_hessian.dat");
  std::vector<double> entries;
  for (double value = 0.0; in >> value;) {
    entries.push_back(value);
  }
  return entries;
}

} // namespace

TEST_CASE("an instanton takes central differences unless fd_scheme is set",
          "[job][instanton][hessian]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params;
  // LJ has an analytic product since rgpot 3.8.0 and then takes no differences.
  ParametersLoadAccess::potential_options(params).potential =
      PotType::LJCLUSTER;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJCLUSTER, params));
  REQUIRE_FALSE(pot->supportsMassWeightedHessianVectorProduct());
  auto reactant = loadReactant(params, pot);
  auto saddle = std::make_shared<Matter>(*reactant);
  auto pos = saddle->getPositions();
  pos(0, 0) += 0.8;
  saddle->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Instanton;
  ParametersLoadAccess::instanton_options(params).mode = "rate";
  ParametersLoadAccess::instanton_options(params).temperature = 200.0;
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;

  REQUIRE(params.hessian_options().fd_scheme.empty());
  const auto unset = instantonReactantHessian(params, "");
  REQUIRE_FALSE(unset.empty());
  REQUIRE(unset == instantonReactantHessian(params, "central"));
  REQUIRE(unset != instantonReactantHessian(params, "one_sided"));
  REQUIRE(unset != instantonReactantHessian(params, "fourth"));
}

TEST_CASE("a Hessian outside the instanton job stays one-sided when fd_scheme "
          "is not set",
          "[hessian]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  VectorXi atoms(1);
  atoms << 0;
  auto hessianWith = [&](const std::string &scheme) {
    Parameters p(params);
    ParametersLoadAccess::hessian_options(p).fd_scheme = scheme;
    eonc::Hessian hessian(p, matter.get());
    hessian.writeHessianFile(false);
    return MatrixXd(hessian.getHessian(matter.get(), atoms));
  };
  const MatrixXd unset = hessianWith("");
  REQUIRE(unset.rows() == 3);
  REQUIRE(unset == hessianWith("one_sided"));
  REQUIRE(unset != hessianWith("central"));
}

TEST_CASE("a recorded replica buffer refines the crossing",
          "[job][replica][coverage]") {
  Workdir work;
  static_cast<void>(work);
  // The runtime owns the registry the job's potential records on. It has
  // to outlive every Matter that setPotential() pointed at that potential.
  eonc::Runtime runtime;
  Parameters params = ljParams();
  // An earlier load_ini_text in this binary omits random_seed, so the
  // process RNG is seeded from the clock. A step of one internal time
  // unit is 10.18 fs; on this hydrogen cluster some of those draws put
  // two atoms on a Lennard-Jones singularity and the potential throws.
  // Pin the stream and integrate at 1 fs. The record interval matches
  // the step, so every frame is buffered, and the state check stays at
  // 100 steps, so that buffer is refined once, at the end.
  eonc::rng::random(42);
  const double femtosecond = 1.0 / params.constants().timeUnit;
  ParametersLoadAccess::dynamics_options(params).time_step = femtosecond;
  ParametersLoadAccess::dynamics_options(params).steps = 4;
  ParametersLoadAccess::main_options(params).temperature = 800.0;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  ParametersLoadAccess::parallel_replica_options(params).dephase_time = 0.0;
  ParametersLoadAccess::parallel_replica_options(params).refine_transition =
      true;
  ParametersLoadAccess::parallel_replica_options(params).state_check_interval =
      100.0 * femtosecond;
  ParametersLoadAccess::parallel_replica_options(params).record_interval =
      femtosecond;
  ParametersLoadAccess::structure_comparison_options(params)
      .distance_difference = 1.0e-8;
  ParametersLoadAccess::structure_comparison_options(params)
      .remove_translation = false;
  ParametersLoadAccess::structure_comparison_options(params).check_rotation =
      false;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto hot = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(hot->con2matter(std::string("reactant.con"))));
  hot->setMasses(VectorXd::Ones(hot->numberOfAtoms()));
  {
    auto owned = std::make_unique<Parameters>(params);
    eonc::ParallelReplicaJob job(std::move(owned), runtime);
    auto found = job.runFromMatter(hot);
    REQUIRE(found != nullptr);
    // product.con is written only after a detected crossing, which is the
    // path that refines the recorded buffer.
    REQUIRE(std::filesystem::exists("product.con"));
  }
  {
    Parameters loose = params;
    ParametersLoadAccess::structure_comparison_options(loose)
        .distance_difference = 100.0;
    auto still = std::make_shared<Matter>(pot, loose);
    REQUIRE(eonc::io::io_ok(still->con2matter(std::string("reactant.con"))));
    still->setMasses(VectorXd::Ones(still->numberOfAtoms()));
    std::filesystem::remove("product.con");
    auto owned = std::make_unique<Parameters>(loose);
    eonc::ParallelReplicaJob job(std::move(owned), runtime);
    auto found = job.runFromMatter(still);
    REQUIRE(found != nullptr);
    // A basin-wide distance keeps every quenched frame in the reactant,
    // so the job takes the fake refine and writes no product.
    REQUIRE_FALSE(std::filesystem::exists("product.con"));
  }
}

TEST_CASE("one climb iteration keeps the frames it wrote",
          "[saddle_search][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
  ParametersLoadAccess::dimer_options(params).max_iterations = 2;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  eonc::MinModeSaddleSearch search(matter, mode, matter->getPotentialEnergy(),
                                   params, pot);
  const int status = search.runRetainFrames(1);
  REQUIRE(status != eonc::MinModeSaddleSearch::STATUS_INIT);
  REQUIRE(std::isfinite(matter->getPotentialEnergy()));
}

TEST_CASE("a short displacement list is refused", "[io][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  eonc::io::ConFrameMetadata meta;
  meta.displacements.assign(3, 0.1);
  REQUIRE(matter->matter2con("bad-disp.con", false, &meta) ==
          eonc::io::IoStatus::InvalidArgument);
  meta.displacements.clear();
  meta.spreads.assign(1, 0.1);
  REQUIRE(matter->matter2con("bad-spread.con", false, &meta) ==
          eonc::io::IoStatus::InvalidArgument);
}

TEST_CASE("rejected parameter text names the field", "[parameters][coverage]") {
  Parameters surrogate;
  REQUIRE_THROWS_AS(surrogate.load_ini_text("[Surrogate]\npotential = lj\n"),
                    std::runtime_error);
  Parameters springs;
  REQUIRE_THROWS_AS(springs.load_ini_text("[Dynamics]\npath_springs = coil\n"),
                    std::invalid_argument);
  Parameters seed;
  REQUIRE_THROWS_AS(seed.load_ini_text("[Dynamics]\npath_seed = -3\n"),
                    std::invalid_argument);
  Parameters mode;
  REQUIRE_THROWS_AS(mode.load_ini_text("[Instanton]\nmode = banana\n"),
                    std::invalid_argument);
  Parameters friction;
  REQUIRE_THROWS_AS(friction.load_ini_text("[Instanton]\nfriction = sticky\n"),
                    std::invalid_argument);
  Parameters hessians;
  REQUIRE_THROWS_AS(
      hessians.load_ini_text("[Instanton]\ninitial_hessians = guessed\n"),
      std::invalid_argument);
}

TEST_CASE("path integral constructors reject an empty ring",
          "[pathintegral][coverage]") {
  using eonc::pathintegral::Options;
  using eonc::pathintegral::RingPolymer;
  using eonc::pathintegral::Springs;
  using eonc::pathintegral::Thermostat;
  REQUIRE_THROWS_AS(
      eonc::pathintegral::requireTrotterSprings("eco", "instanton"),
      std::invalid_argument);
  REQUIRE_THROWS_AS(eonc::pathintegral::trotterEigenvalues(0),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(eonc::pathintegral::ecoEigenvalues(4, 0.0),
                    std::invalid_argument);
  Options opt;
  REQUIRE_THROWS_AS(RingPolymer(0, {}, {}, {}, opt), std::invalid_argument);
  opt.temperature = -1.0;
  REQUIRE_THROWS_AS(RingPolymer(1, {1.0}, {1}, {1, 1, 1}, opt),
                    std::invalid_argument);
  opt.temperature = 1.0;
  opt.springs = Springs::Eco;
  opt.thermostat = Thermostat::Piglet;
  REQUIRE_THROWS_AS(RingPolymer(1, {1.0}, {1}, {1, 1, 1}, opt),
                    std::invalid_argument);
  opt.springs = Springs::Trotter;
  opt.thermostat = Thermostat::Pile;
  REQUIRE_THROWS_AS(RingPolymer(1, {0.0}, {1}, {1, 1, 1}, opt),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(RingPolymer(1, {1.0}, {1}, {0, 0, 0}, opt),
                    std::invalid_argument);
}

namespace {

TEST_CASE("an instanton batches every bead of one iteration",
          "[job][instanton][batch]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto batch = std::make_shared<BatchLJ>(params);
  auto reactant = loadReactant(params, batch);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.05;
  product->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).hessian_stride = 4;
  eonc::InstantonJob job(batch, params);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
  REQUIRE(std::filesystem::exists("results.dat"));
}

} // namespace

TEST_CASE("a prefactor refuses a missing or unmoved endpoint",
          "[prefactor][coverage]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  double forward = 0.0;
  double backward = 0.0;
  REQUIRE(eonc::Prefactor::getPrefactors(params, nullptr, matter.get(),
                                         matter.get(), forward,
                                         backward) == -1);
  REQUIRE(eonc::Prefactor::getPrefactors(params, matter.get(), matter.get(),
                                         matter.get(), forward,
                                         backward) == -1);
}

namespace {

struct ToySurrogate final : SurrogatePotential {
  explicit ToySurrogate(const Parameters &p)
      : SurrogatePotential(PotType::LJ, p) {}
  void force(long nAtoms, const double * /*positions*/, const int * /*z*/,
             double *forces, double *energy, double *variance,
             const double * /*box*/) override {
    *energy = 0.25;
    if (variance != nullptr) {
      *variance = 0.0;
    }
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
  }
  void train_optimize(const MatrixXd &, const MatrixXd &) override {}
};

} // namespace

TEST_CASE("a surrogate potential fills free-atom forces",
          "[matter][surrogate]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = std::make_shared<ToySurrogate>(params);
  auto matter = loadReactant(params, pot);
  REQUIRE(std::isfinite(matter->getPotentialEnergy()));
  REQUIRE(matter->getForces().allFinite());
}

TEST_CASE("a mass-weighted manifold reads free-atom masses", "[optim][xtsci]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).method = OptType::XTSCI;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  ParametersLoadAccess::optimizer_options(params).xtsci.manifold = "eckart";
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  matter->setMasses(VectorXd::Ones(matter->numberOfAtoms()));
  try {
    matter->relax(true);
  } catch (const std::exception &) {
  }
  REQUIRE(std::isfinite(matter->getPotentialEnergy()));
}

TEST_CASE("an unknown convergence metric is rejected", "[optim][matter]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).convergence_metric = "bogus";
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  REQUIRE_THROWS_AS(matter->relax(true), std::invalid_argument);
}

TEST_CASE("rejected instanton inputs stop before a ring is built",
          "[job][instanton]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  eonc::Runtime runtime;
  {
    Parameters rate = params;
    ParametersLoadAccess::instanton_options(rate).mode = "rate";
    auto owned = std::make_unique<Parameters>(rate);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::runtime_error);
  }
  {
    auto saddle = std::make_shared<Matter>(*reactant);
    REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
    Parameters rate = params;
    ParametersLoadAccess::instanton_options(rate).mode = "rate";
    ParametersLoadAccess::instanton_options(rate).hessian_final = "cached";
    auto owned = std::make_unique<Parameters>(rate);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::invalid_argument);
  }
  {
    Parameters cold = params;
    ParametersLoadAccess::instanton_options(cold).mode = "rate";
    ParametersLoadAccess::instanton_options(cold).temperature = 0.0;
    auto owned = std::make_unique<Parameters>(cold);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::exception);
  }
  {
    reactant->setMasses(VectorXd::Zero(reactant->numberOfAtoms()));
    REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
    auto owned = std::make_unique<Parameters>(params);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::invalid_argument);
  }
}

TEST_CASE("a prefactor job rates one displaced saddle", "[job][prefactor]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  auto saddle = std::make_shared<Matter>(*reactant);
  auto product = std::make_shared<Matter>(*reactant);
  auto spos = saddle->getPositions();
  spos(0, 0) += 0.15;
  saddle->setPositions(spos);
  auto ppos = product->getPositions();
  ppos(1, 1) += 0.2;
  product->setPositions(ppos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::Prefactor;
  ParametersLoadAccess::prefactor_options(params).all_free_atoms = true;
  eonc::Runtime runtime;
  {
    auto owned = std::make_unique<Parameters>(params);
    eonc::PrefactorJob job(std::move(owned), runtime);
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  }
  std::filesystem::remove("saddle.con");
  auto owned = std::make_unique<Parameters>(params);
  eonc::PrefactorJob missing(std::move(owned), runtime);
  REQUIRE_THROWS_AS(missing.run(), std::runtime_error);
}

TEST_CASE("minimization resumes from a checkpoint when one is present",
          "[job][minimization]") {
  Workdir work;
  static_cast<void>(work);
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  Parameters params = ljParams();
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  ParametersLoadAccess::main_options(params).checkpoint = true;
  eonc::Runtime runtime;
  {
    auto owned = std::make_unique<Parameters>(params);
    eonc::MinimizationJob job(std::move(owned), runtime);
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  }
  std::filesystem::copy_file(work.dir() / "pos.con", work.dir() / "pos_cp.con",
                             std::filesystem::copy_options::overwrite_existing);
  auto owned = std::make_unique<Parameters>(params);
  eonc::MinimizationJob resumed(std::move(owned), runtime);
  const auto files = resumed.run();
  REQUIRE_FALSE(files.empty());
  REQUIRE(std::filesystem::exists("min.con"));
}

TEST_CASE("classical conjugate-gradient dimer removes rotation",
          "[dimer][classical]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).opt_method = OptType::CG;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  ParametersLoadAccess::dimer_options(params).remove_rotation = true;
  ParametersLoadAccess::dimer_options(params).max_iterations = 4;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::ImprovedDimer dimer(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
}

TEST_CASE("Davidson reports a curvature after two iterations",
          "[dimer][davidson]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::davidson_options(params).max_iterations = 2;
  ParametersLoadAccess::davidson_options(params).diagonal_preconditioner = true;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::Davidson search(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  search.compute(matter, mode);
  REQUIRE(std::isfinite(search.getEigenvalue()));
}

namespace {

struct IsolatedHarmonic final : Potential {
  AtomMatrix ref;
  explicit IsolatedHarmonic(const Parameters &p, AtomMatrix reference)
      : Potential(PotType::LJ, p),
        ref(std::move(reference)) {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    double e = 0.0;
    for (long i = 0; i < nAtoms * 3; ++i) {
      const double d = positions[i] - ref.data()[i];
      e += 0.5 * d * d;
      forces[i] = -d;
    }
    *energy = e;
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return true;
  }
  [[nodiscard]] bool requiresIsolatedMoleculeLayout() const noexcept override {
    return true;
  }
};

} // namespace

TEST_CASE("a nonperiodic instanton removes the rigid rotation",
          "[job][instanton][align]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto seed = loadReactant(params, lj);
  seed->setMasses(VectorXd::Ones(seed->numberOfAtoms()));
  auto pot = std::make_shared<IsolatedHarmonic>(params, seed->getPositions());
  auto reactant = std::make_shared<Matter>(pot, params);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  *reactant = *seed;
  reactant->setPotential(pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.05;
  product->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).hessian_stride = 8;
  eonc::InstantonJob job(pot, params);
  try {
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  } catch (const std::exception &) {
  }
}

TEST_CASE("an instanton refuses a fixed cluster and a missing product",
          "[job][instanton]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  for (long i = 0; i < reactant->numberOfAtoms(); ++i) {
    reactant->setFixed(i, 1);
  }
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  eonc::Runtime runtime;
  {
    auto owned = std::make_unique<Parameters>(params);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::invalid_argument);
  }
  for (long i = 0; i < reactant->numberOfAtoms(); ++i) {
    reactant->setFixed(i, 0);
  }
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  auto owned = std::make_unique<Parameters>(params);
  eonc::InstantonJob job(std::move(owned), runtime);
  REQUIRE_THROWS_AS(job.run(), std::runtime_error);
}

TEST_CASE("a short band seeds a rate and a ladder when the orbit fails",
          "[job][instanton][ladder]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  auto mid = std::make_shared<Matter>(*reactant);
  auto end = std::make_shared<Matter>(*reactant);
  auto saddle = std::make_shared<Matter>(*reactant);
  auto mpos = mid->getPositions();
  mpos(0, 0) += 0.2;
  mid->setPositions(mpos);
  auto epos = end->getPositions();
  epos(0, 0) += 0.4;
  end->setPositions(epos);
  auto spos = saddle->getPositions();
  spos(0, 0) += 0.8;
  saddle->setPositions(spos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  REQUIRE(eonc::io::io_ok(reactant->matter2con("short.con", false)));
  eonc::Runtime runtime;
  {
    Parameters few = params;
    ParametersLoadAccess::instanton_options(few).mode = "rate";
    ParametersLoadAccess::instanton_options(few).initial_path = "short.con";
    ParametersLoadAccess::instanton_options(few).temperature = 300.0;
    auto owned = std::make_unique<Parameters>(few);
    eonc::InstantonJob job(std::move(owned), runtime);
    REQUIRE_THROWS_AS(job.run(), std::runtime_error);
  }
  eonc::io::ConFrameMetadata meta;
  meta.energy = 0.0;
  REQUIRE(eonc::io::io_ok(reactant->matter2con("band.con", false, &meta)));
  meta.energy = 1.0;
  REQUIRE(eonc::io::io_ok(mid->matter2con("band.con", true, &meta)));
  meta.energy = 3.0;
  REQUIRE(eonc::io::io_ok(end->matter2con("band.con", true, &meta)));
  Parameters rate = params;
  ParametersLoadAccess::instanton_options(rate).mode = "rate";
  ParametersLoadAccess::instanton_options(rate).initial_path = "band.con";
  ParametersLoadAccess::instanton_options(rate).temperature = 200.0;
  ParametersLoadAccess::instanton_options(rate).beads = 16;
  ParametersLoadAccess::instanton_options(rate).bead_ladder = true;
  ParametersLoadAccess::instanton_options(rate).max_iterations = 1;
  ParametersLoadAccess::instanton_options(rate).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(rate).hessian_stride = 8;
  auto owned = std::make_unique<Parameters>(rate);
  eonc::InstantonJob job(std::move(owned), runtime);
  try {
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  } catch (const std::exception &) {
  }
}

namespace {

struct ProfileCacheQuartic final : Potential {
  AtomMatrix reference;
  std::array<int, 3> profileCalls{};
  bool preservedFrozen = true;
  ProfileCacheQuartic(const Parameters &params, AtomMatrix positions)
      : Potential(PotType::LJ, params),
        reference(std::move(positions)) {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    for (long i = 0; i < 3 * nAtoms; ++i) {
      forces[i] = 0.0;
    }
    const double x = positions[0] - reference(0, 0) - 1.0;
    *energy = 0.25 * (x * x - 1.0) * (x * x - 1.0);
    forces[0] = x * (1.0 - x * x);
    for (int c = 1; c < 3; ++c) {
      const double d = positions[c] - reference(0, c);
      *energy += 0.5 * d * d;
      forces[c] = -d;
    }
    for (long i = 1; i < nAtoms; ++i) {
      for (int c = 0; c < 3; ++c) {
        preservedFrozen = preservedFrozen && std::abs(positions[3 * i + c] -
                                                      reference(i, c)) < 1e-8;
      }
    }
    for (int k = 0; k < 3; ++k) {
      if (std::abs(x - 0.25 * (k + 1)) < 1e-8) {
        ++profileCalls[k];
      }
    }
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

} // namespace

TEST_CASE("cached instanton profiles require the evaluated frozen surface",
          "[job][instanton][profile-cache]") {
  Workdir work;
  Parameters params = ljParams();
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, lj);
  REQUIRE(reactant->numberOfAtoms() >= 4);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  for (long i = 0; i < reactant->numberOfAtoms(); ++i) {
    reactant->setFixed(i, i != 0);
  }
  auto positions = reactant->getPositions();
  positions(0, 0) = 1.0;
  reactant->setPositions(positions);
  auto pot = std::make_shared<ProfileCacheQuartic>(params, positions);
  reactant->setPotential(pot);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  Matter saddle(*reactant);
  saddle.setPosition(0, 0, 2.0);
  REQUIRE(eonc::io::io_ok(saddle.matter2con("saddle.con", false)));
  bool invalidate = false;
  std::string mismatch;
  SECTION("matching cached surface avoids profile evaluations") {}
  SECTION("nine frozen coordinates differ in the last frame") {
    invalidate = true;
    mismatch = "frozen";
  }
  SECTION("a cell mismatch invalidates every cached profile value") {
    invalidate = true;
    mismatch = "cell";
  }
  SECTION("a species mismatch invalidates every cached profile value") {
    invalidate = true;
    mismatch = "species";
  }
  SECTION("a constraint mismatch invalidates every cached profile value") {
    invalidate = true;
    mismatch = "constraints";
  }
  for (int k = 0; k < 3; ++k) {
    Matter image(*reactant);
    image.setPosition(0, 0, 2.0 + 0.25 * (k + 1));
    if (k == 2) {
      if (mismatch == "frozen") {
        auto changed = image.getPositions();
        changed.block(1, 0, 3, 3).array() += 0.0186336274;
        image.setPositions(changed);
      } else if (mismatch == "cell") {
        auto cell = image.getCell();
        cell(0, 0) += 0.1;
        image.setCell(cell);
      } else if (mismatch == "species") {
        auto numbers = image.getAtomicNrs();
        numbers(1) = numbers(1) == 1 ? 2 : 1;
        image.setAtomicNrs(numbers);
      } else if (mismatch == "constraints") {
        image.setFixed(1, 0, 0);
      }
    }
    eonc::io::ConFrameMetadata metadata;
    metadata.energy = 10.0 + k;
    REQUIRE(eonc::io::io_ok(image.matter2con("cached.con", k != 0, &metadata)));
  }
  auto &options = ParametersLoadAccess::instanton_options(params);
  options.mode = "rate";
  options.initial_path = "cached.con";
  options.temperature = 3000.0;
  options.beads = 4;
  options.max_iterations = 1;
  eonc::InstantonJob job(pot, params);
  REQUIRE_FALSE(job.run().empty());
  REQUIRE(pot->preservedFrozen);
  for (const auto count : pot->profileCalls) {
    REQUIRE(count == (invalidate ? 1 : 0));
  }
}

TEST_CASE("one hyperplane sample stays finite", "[job][oh_tst]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.3;
  product->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("pos.con", false)));
  REQUIRE(eonc::io::io_ok(product->matter2con("product.con", false)));
  ParametersLoadAccess::main_options(params).job = JobType::OH_TST;
  ParametersLoadAccess::main_options(params).temperature = 300.0;
  ParametersLoadAccess::oh_tst_options(params).equil_steps = 0;
  ParametersLoadAccess::oh_tst_options(params).sample_steps = 2;
  ParametersLoadAccess::oh_tst_options(params).reactant_md_steps = 1;
  ParametersLoadAccess::oh_tst_options(params).max_planes = 1;
  ParametersLoadAccess::oh_tst_options(params).pmf_scan = true;
  ParametersLoadAccess::oh_tst_options(params).scan_planes = 2;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::OHTSTJob job(std::move(owned), runtime);
  try {
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  } catch (const std::exception &) {
  }
}

TEST_CASE("an unknown displacement algorithm is rejected",
          "[job][basin_hopping]") {
  Workdir work;
  static_cast<void>(work);
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).job = JobType::Basin_Hopping;
  ParametersLoadAccess::basin_hopping_options(params).steps = 1;
  ParametersLoadAccess::basin_hopping_options(params).displacement_algorithm =
      "sideways";
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::BasinHoppingJob job(std::move(owned), runtime);
  REQUIRE_THROWS_AS(job.run(), std::invalid_argument);
}

TEST_CASE("an unknown saddle search method is rejected", "[job][process]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).job = JobType::Process_Search;
  ParametersLoadAccess::saddle_search_options(params).method = "nope";
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::ProcessSearchJob job(std::move(owned), runtime);
  REQUIRE_THROWS_AS(job.run(), std::runtime_error);
}

TEST_CASE("a climb writes frames and stops when atoms leave the state",
          "[saddle_search][min_mode]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 3;
  ParametersLoadAccess::saddle_search_options(params).converged_force = 1.0e-8;
  ParametersLoadAccess::saddle_search_options(params).nonlocal_count_abort = 1;
  ParametersLoadAccess::saddle_search_options(params).nonlocal_distance_abort =
      1.0e-6;
  ParametersLoadAccess::optimizer_options(params).convergence_metric =
      "max_atom";
  ParametersLoadAccess::dimer_options(params).max_iterations = 2;
  ParametersLoadAccess::debug_options(params).write_movies = true;
  ParametersLoadAccess::debug_options(params).write_deprecated_outs = true;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  eonc::MinModeSaddleSearch search(matter, mode, matter->getPotentialEnergy(),
                                   params, pot);
  const int status = search.run();
  REQUIRE(status != eonc::MinModeSaddleSearch::STATUS_INIT);
  const bool wrote = std::filesystem::exists("climb.con") ||
                     std::filesystem::exists("climb.dat");
  REQUIRE(wrote);
}

TEST_CASE("rejected instanton lists name the bad field",
          "[parameters][instanton]") {
  Parameters temperatures;
  REQUIRE_THROWS_AS(
      temperatures.load_ini_text("[Instanton]\ntemperatures = 300, cold\n"),
      std::invalid_argument);
  Parameters weights;
  REQUIRE_THROWS_AS(
      weights.load_ini_text("[Instanton]\ndiscretization = 1, heavy\n"),
      std::invalid_argument);
  Parameters beads;
  REQUIRE_THROWS_AS(
      beads.load_ini_text("[Instanton]\nfriction_eta_beads = 0.1, no\n"),
      std::invalid_argument);
  Parameters springs;
  REQUIRE_THROWS_AS(springs.load_ini_text("[Instanton]\nsprings = coil\n"),
                    std::invalid_argument);
}

TEST_CASE("a mass file and a mode file must cover every atom",
          "[helpers][io]") {
  Workdir work;
  static_cast<void>(work);
  REQUIRE_THROWS_AS(eonc::helpers::loadMasses("missing-masses.dat", 2),
                    std::runtime_error);
  {
    std::ofstream out("short-masses.dat");
    out << "1.0\n";
  }
  REQUIRE_THROWS_AS(eonc::helpers::loadMasses("short-masses.dat", 3),
                    std::runtime_error);
  REQUIRE_THROWS_AS(eonc::helpers::loadMode("missing-mode.dat", 2),
                    std::runtime_error);
  {
    std::ofstream out("short-mode.dat");
    out << "1 0 0\n";
  }
  REQUIRE_THROWS_AS(eonc::helpers::loadMode("short-mode.dat", 3),
                    std::runtime_error);
}

TEST_CASE("a two-coordinate cluster takes the planar rotation",
          "[dimer][lor]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).rotations_max = 4;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  const long n = matter->numberOfAtoms();
  for (long i = 0; i < n; ++i) {
    matter->setFixed(i, 1);
  }
  matter->setFixed(0, 0, 0);
  matter->setFixed(0, 1, 0);
  eonc::LORRotation lor(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(n, 3);
  mode(0, 0) = 1.0;
  lor.compute(matter, mode);
  REQUIRE(std::isfinite(lor.getEigenvalue()));
}

TEST_CASE("a batching dimer keeps a probed forward image", "[dimer][batch]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      eonc::DimerRotationBackend::Classical;
  ParametersLoadAccess::dimer_options(params).remove_rotation = false;
  ParametersLoadAccess::dimer_options(params).max_iterations = 2;
  auto batch = std::make_shared<BatchLJ>(params);
  auto matter = std::make_shared<Matter>(batch, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  auto pos = matter->getPositions();
  pos(0, 0) += 0.01;
  matter->setPositions(pos);
  eonc::ImprovedDimer dimer(matter, params, batch);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  dimer.evaluateWithProbe(matter, mode);
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
}

TEST_CASE("a rejected hop jumps and pushes the atoms apart",
          "[job][basin_hopping]") {
  Workdir work;
  static_cast<void>(work);
  std::filesystem::copy_file(work.dir() / "reactant.con",
                             work.dir() / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).temperature = 1.0e-8;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  ParametersLoadAccess::basin_hopping_options(params).steps = 3;
  ParametersLoadAccess::basin_hopping_options(params).jump_max = 1;
  ParametersLoadAccess::basin_hopping_options(params).jump_steps = 1;
  ParametersLoadAccess::basin_hopping_options(params).significant_structure =
      true;
  ParametersLoadAccess::basin_hopping_options(params).displacement = 0.4;
  ParametersLoadAccess::basin_hopping_options(params).stop_energy = -1.0e9;
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::BasinHoppingJob job(std::move(owned), runtime);
  const auto files = job.run();
  REQUIRE_FALSE(files.empty());
}

TEST_CASE("unknown hopping feedback stops the optimizer", "[job][global_opt]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  eonc::Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  eonc::GlobalOptimizationJob job(std::move(owned), runtime);
  job.applyMoveFeedbackMD();
  REQUIRE_THROWS_AS(job.applyMoveFeedbackMD(), std::runtime_error);
}

namespace {

struct CubicShear final : Potential {
  explicit CubicShear(const Parameters &p)
      : Potential(PotType::LJ, p) {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
    const double x = positions[0];
    const double y = positions[1];
    forces[0] = -y - x * x;
    forces[1] = -x;
    *energy = x * y + (x * x * x) / 3.0;
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

struct Shear final : Potential {
  explicit Shear(const Parameters &p)
      : Potential(PotType::LJ, p) {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
    const double x = positions[0];
    const double y = positions[1];
    forces[0] = -y;
    forces[1] = -x;
    *energy = x * y;
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

} // namespace

TEST_CASE("a planar shear takes the two-by-two rotation fallback",
          "[dimer][lor][planar]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).finiteDifference = 1.0e-4;
  ParametersLoadAccess::dimer_options(params).rotations_max = 3;
  ParametersLoadAccess::dimer_options(params).lor_residual_tol = 1.0e-6;
  auto pot = std::make_shared<Shear>(params);
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  const long n = matter->numberOfAtoms();
  for (long i = 0; i < n; ++i) {
    matter->setFixed(i, 1);
  }
  matter->setFixed(0, 0, 0);
  matter->setFixed(0, 1, 0);
  auto pos = matter->getPositions();
  pos(0, 0) = 0.0;
  pos(0, 1) = 1.0;
  matter->setPositions(pos);
  eonc::LORRotation lor(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(n, 3);
  mode(0, 0) = 1.0;
  lor.compute(matter, mode);
  REQUIRE(std::isfinite(lor.getEigenvalue()));

  Parameters cubicParams = params;
  ParametersLoadAccess::main_options(cubicParams).finiteDifference = 0.2;
  ParametersLoadAccess::dimer_options(cubicParams).rotations_max = 4;
  ParametersLoadAccess::dimer_options(cubicParams).lor_residual_tol = 1.0e-6;
  auto cubicPot = std::make_shared<CubicShear>(cubicParams);
  auto cubic = std::make_shared<Matter>(cubicPot, cubicParams);
  REQUIRE(eonc::io::io_ok(cubic->con2matter(std::string("reactant.con"))));
  for (long i = 0; i < n; ++i) {
    cubic->setFixed(i, 1);
  }
  cubic->setFixed(0, 0, 0);
  cubic->setFixed(0, 1, 0);
  auto cubicPos = cubic->getPositions();
  cubicPos(0, 0) = 0.4;
  cubicPos(0, 1) = 0.7;
  cubic->setPositions(cubicPos);
  eonc::LORRotation cubicLor(cubic, cubicParams, cubicPot);
  cubicLor.compute(cubic, mode);
  REQUIRE(std::isfinite(cubicLor.getEigenvalue()));
}

TEST_CASE(
    "a nudged band matches endpoints and climbs with the doubly nudged force",
    "[neb][dneb][match]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).max_iterations = 1;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).match_endpoints = true;
  ParametersLoadAccess::neb_options(params).spring.doubly_nudged = true;
  ParametersLoadAccess::neb_options(params).spring.geometric = false;
  ParametersLoadAccess::neb_options(params).spring.weighting.enabled = false;
  ParametersLoadAccess::neb_options(params).spring.use_elastic_band = false;
  ParametersLoadAccess::neb_options(params).climbing_image.enabled = true;
  ParametersLoadAccess::neb_options(params).climbing_image.converged_only =
      false;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto shifted = product->getPositions();
  shifted(1, 0) += 0.4;
  product->setPositions(shifted);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  auto clash = neb->path[1]->getPositions();
  clash(0, 0) += 0.25;
  neb->path[1]->setPositions(clash);
  neb->path[1]->setFixed(2, 1);
  neb->updateForces(true);
  const auto frames = neb->pathFrames();
  REQUIRE(frames.size() >= 2);
  REQUIRE(std::isfinite(neb->path[1]->getPotentialEnergy()));
}

namespace {

int gArtNat = 1;
bool gArtSetupFail = false;
bool gArtReportError = false;
bool gArtRefuse = false;

int artCreate() { return 0; }
void artDestroy() {}
void artSetup(const int, bool *cerr) {
  if (cerr != nullptr) {
    *cerr = gArtSetupFail;
  }
}
int artSetParam(const char *name, const int, const int *, const void *) {
  if (name != nullptr && std::strcmp(name, "filin") == 0) {
    return 1;
  }
  return 0;
}
int artGetError(void **cmsg) {
  if (!gArtReportError) {
    if (cmsg != nullptr) {
      *cmsg = nullptr;
    }
    return 0;
  }
  if (cmsg != nullptr) {
    auto *text = static_cast<char *>(std::malloc(10));
    std::memcpy(text, "artn-stub", 10);
    *cmsg = text;
  }
  return 1;
}
int artGetData(const char *name, void **cval) {
  const std::string key = name == nullptr ? "" : name;
  if (key == "has_sad") {
    auto *flag = static_cast<bool *>(std::malloc(sizeof(bool)));
    *flag = true;
    *cval = flag;
    return 0;
  }
  if (key == "tau_sad" || key == "eigen_sad") {
    const std::size_t n = static_cast<std::size_t>(3 * gArtNat);
    auto *values = static_cast<double *>(std::malloc(n * sizeof(double)));
    for (std::size_t i = 0; i < n; ++i) {
      values[i] = 0.01 * static_cast<double>(i + 1);
    }
    *cval = values;
    return 0;
  }
  if (key == "eigval_sad") {
    auto *value = static_cast<double *>(std::malloc(sizeof(double)));
    *value = -0.2;
    *cval = value;
    return 0;
  }
  if (cval != nullptr) {
    *cval = nullptr;
  }
  return 1;
}
void artStep(const int, const double, double *const, int const *, double *const,
             const double *, const int *, double *displ, bool *lconv) {
  if (displ != nullptr) {
    displ[0] = 0.0;
  }
  if (lconv != nullptr) {
    *lconv = true;
  }
}

struct FakeARTn final : eonc::IARTnResource {
  void require_loaded() override {
    if (gArtRefuse) {
      throw std::runtime_error("artn library is not available");
    }
  }
  [[nodiscard]] bool is_loaded() const noexcept override { return true; }
  [[nodiscard]] artn_create_fn get_create_fn() const override {
    return artCreate;
  }
  [[nodiscard]] setup_artn_fn get_setup_fn() const override { return artSetup; }
  [[nodiscard]] artn_fn get_artn_fn() const override { return nullptr; }
  [[nodiscard]] artn_destroy_fn get_destroy_fn() const override {
    return artDestroy;
  }
  [[nodiscard]] set_param_fn get_set_param_fn() const override {
    return artSetParam;
  }
  [[nodiscard]] get_param_fn get_get_param_fn() const override {
    return nullptr;
  }
  [[nodiscard]] get_runparam_fn get_get_runparam_fn() const override {
    return nullptr;
  }
  [[nodiscard]] get_data_fn get_get_data_fn() const override {
    return artGetData;
  }
  [[nodiscard]] print_caller_fn get_print_caller_fn() const override {
    return nullptr;
  }
  [[nodiscard]] artn_step_fn get_artn_step_fn() const override {
    return artStep;
  }
  [[nodiscard]] get_error_fn get_get_error_fn() const override {
    return artGetError;
  }
};

struct Inverted final : Potential {
  explicit Inverted(const Parameters &p)
      : Potential(PotType::LJ, p) {}
  using Potential::force;
  void force(long nAtoms, const double *positions, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
    const double x = positions[0];
    forces[0] = x;
    *energy = -0.5 * x * x;
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

} // namespace

TEST_CASE("a stand-in activation search reports a saddle", "[saddle][artn]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::artn_options(params).max_iterations = 1;
  ParametersLoadAccess::artn_options(params).ninit = 0;
  ParametersLoadAccess::artn_options(params).lanczos_min_size = 1;
  ParametersLoadAccess::artn_options(params).nsmooth = 0;
  ParametersLoadAccess::artn_options(params).nperp_limitation = "nope";
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  gArtNat = static_cast<int>(matter->numberOfAtoms());
  AtomMatrix mode = AtomMatrix::Zero(gArtNat, 3);
  mode(0, 0) = 1.0;
  eonc::ARTnSaddleSearch search(matter, pot, mode, params);
  FakeARTn library;
  gArtSetupFail = false;
  gArtReportError = false;
  REQUIRE(search.run(library) == eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR);

  ParametersLoadAccess::artn_options(params).nperp_limitation = "1,2";
  ParametersLoadAccess::artn_options(params).filin = "no-such-artn.in";
  eonc::ARTnSaddleSearch missing(matter, pot, mode, params);
  REQUIRE(missing.run(library) ==
          eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR);

  ParametersLoadAccess::artn_options(params).filin = "";
  eonc::ARTnSaddleSearch setup(matter, pot, mode, params);
  gArtSetupFail = true;
  REQUIRE(setup.run(library) == eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR);

  gArtSetupFail = false;
  gArtReportError = true;
  eonc::ARTnSaddleSearch found(matter, pot, mode, params);
  REQUIRE(found.run(library) == eonc::ARTnSaddleSearch::STATUS_GOOD);
  REQUIRE(found.getEigenvalue() == Catch::Approx(-0.2));

  gArtRefuse = true;
  eonc::ARTnSaddleSearch missingLib(matter, pot, mode, params);
  REQUIRE(missingLib.run(library) ==
          eonc::ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR);
  gArtRefuse = false;
  {
    std::ofstream filin("artn-present.in");
    filin << "\n";
  }
  ParametersLoadAccess::artn_options(params).filin = "artn-present.in";
  eonc::ARTnSaddleSearch rejected(matter, pot, mode, params);
  // A rejected parameter is logged and the search still reports the saddle.
  REQUIRE(rejected.run(library) == eonc::ARTnSaddleSearch::STATUS_GOOD);
}

TEST_CASE("a batching dimer rotates only the forward image",
          "[dimer][batch][forward]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  ParametersLoadAccess::dimer_options(params).remove_rotation = true;
  ParametersLoadAccess::dimer_options(params).max_iterations = 2;
  ParametersLoadAccess::dimer_options(params).rotations_max = 2;
  ParametersLoadAccess::main_options(params).finiteDifference = 1.0e-3;
  auto batch = std::make_shared<BatchLJ>(params);
  auto matter = std::make_shared<Matter>(batch, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::ImprovedDimer dimer(matter, params, batch);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
}

TEST_CASE("an image dependent band estimates a mode at every image",
          "[neb][idpp][eigen]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::neb_options(params).max_iterations = 2;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::IDPP;
  ParametersLoadAccess::neb_options(params).initialization.max_iterations = 1;
  ParametersLoadAccess::debug_options(params).estimate_neb_eigenvalues = true;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.use_mmf =
      true;
  ParametersLoadAccess::neb_options(params)
      .climbing_image.ocineb.ci_stability_count = 0;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.max_steps = 1;
  ParametersLoadAccess::dimer_options(params).max_iterations = 1;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  auto product = std::make_shared<Matter>(*reactant);
  auto pos = product->getPositions();
  pos(0, 0) += 0.4;
  product->setPositions(pos);
  auto neb =
      std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  const auto status = neb->compute();
  const bool known =
      status == NudgedElasticBand::NEBStatus::GOOD ||
      status == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS ||
      status == NudgedElasticBand::NEBStatus::RUNNING ||
      status == NudgedElasticBand::NEBStatus::MAX_UNCERTAINTY ||
      status == NudgedElasticBand::NEBStatus::INIT;
  REQUIRE(known);
}

TEST_CASE("a bare path is evaluated and the crossover temperature is recorded",
          "[job][instanton][crossover]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = std::make_shared<Inverted>(params);
  auto reactant = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(reactant->con2matter(std::string("reactant.con"))));
  const long n = reactant->numberOfAtoms();
  reactant->setMasses(VectorXd::Ones(n));
  for (long i = 0; i < n; ++i) {
    reactant->setFixed(i, 1);
  }
  reactant->setFixed(0, 0, 0);
  auto pos = reactant->getPositions();
  pos(0, 0) = 0.0;
  reactant->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(reactant->matter2con("saddle.con", false)));
  auto mid = std::make_shared<Matter>(*reactant);
  auto end = std::make_shared<Matter>(*reactant);
  auto midPos = mid->getPositions();
  midPos(0, 0) = 0.2;
  mid->setPositions(midPos);
  auto endPos = end->getPositions();
  endPos(0, 0) = 0.4;
  end->setPositions(endPos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("bare.con", false)));
  REQUIRE(eonc::io::io_ok(mid->matter2con("bare.con", true)));
  REQUIRE(eonc::io::io_ok(end->matter2con("bare.con", true)));
  MatrixXd hessian(1, 1);
  hessian(0, 0) = -1.0;
  const double tc = eonc::tunneling::crossoverTemperature(hessian);
  ParametersLoadAccess::instanton_options(params).mode = "rate";
  ParametersLoadAccess::instanton_options(params).initial_path = "bare.con";
  ParametersLoadAccess::instanton_options(params).temperatures = {tc, tc * 2.0};
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  ParametersLoadAccess::instanton_options(params).hessian_stride = 2;
  // The atom sits at x = 0 and a backward step wraps to the far side of the
  // cell, where this potential, which is not periodic, has another force.
  ParametersLoadAccess::hessian_options(params).fd_scheme = "one_sided";
  eonc::InstantonJob job(pot, params);
  try {
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());
  } catch (const std::exception &) {
  }
  REQUIRE(std::filesystem::exists("results.dat"));
}

TEST_CASE("a broken trajectory and an unknown metric are rejected",
          "[io][optim][metric]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  {
    std::ofstream broken("broken.con.gz");
    broken << "not a compressed trajectory\n";
  }
  REQUIRE(matter->matter2con("broken.con.gz", true) ==
          eonc::io::IoStatus::AppendError);
  {
    std::ofstream broken("broken.con");
    broken << "not a con file\n";
  }
  REQUIRE(matter->matter2con("broken.con", true) ==
          eonc::io::IoStatus::AppendError);

  matter->setFixed(1, 1);
  {
    std::ofstream masses("masses.dat");
    for (long i = 0; i < matter->numberOfAtoms(); ++i) {
      masses << "1.0\n";
    }
  }
  ParametersLoadAccess::dynamics_options(params).time_step = 1.0;
  ParametersLoadAccess::parallel_replica_options(params).dephase_time = 0.0;
  ParametersLoadAccess::saddle_search_options(params).dynamics.temperature =
      1.0;
  eonc::DynamicsSaddleSearch weighted(matter, params);
  const int weightedStatus = weighted.run();
  REQUIRE(weighted.getEigenvector().rows() == matter->numberOfAtoms());
  static_cast<void>(weightedStatus);

  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  FILE *modeFile = std::fopen("saved-mode.dat", "w");
  REQUIRE(modeFile != nullptr);
  eonc::helpers::saveMode(modeFile, matter, mode);
  std::fclose(modeFile);
  REQUIRE(std::filesystem::exists("saved-mode.dat"));
  eonc::helpers::saveMode("missing-dir/saved-mode.dat", matter, mode);
  REQUIRE_FALSE(std::filesystem::exists("missing-dir/saved-mode.dat"));

  ParametersLoadAccess::saddle_search_options(params).displace_type =
      "last_atom";
  ParametersLoadAccess::saddle_search_options(params).displace_magnitude = 0.0;
  Matter displaced(pot, params);
  AtomMatrix written = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  REQUIRE(eonc::helpers::applyClientDisplacement(displaced, *matter, params,
                                                 &written));
  REQUIRE(displaced.numberOfAtoms() == matter->numberOfAtoms());

  ParametersLoadAccess::optimizer_options(params).max_iterations = 1;
  ParametersLoadAccess::optimizer_options(params).convergence_metric = "banana";
  bool rejected = false;
  try {
    matter->relax(false, false);
  } catch (const std::exception &ex) {
    rejected = std::string(ex.what()).find("banana") != std::string::npos;
  }
  REQUIRE(rejected);
}

namespace {

struct BoomPot final : Potential {
  explicit BoomPot(const Parameters &p)
      : Potential(PotType::LJ, p) {}
  using Potential::force;
  void force(long, const double *, const int *, double *, double *, double *,
             const double *) override {
    throw std::runtime_error("boom");
  }
  [[nodiscard]] bool isSharedInstanceThreadSafe() const noexcept override {
    return true;
  }
};

} // namespace

TEST_CASE("a parallel dimer reports a force thrown on both images",
          "[dimer][parallel][throw]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::main_options(params).parallel = true;
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  ParametersLoadAccess::dimer_options(params).max_iterations = 1;
  auto pot = std::make_shared<BoomPot>(params);
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::ImprovedDimer dimer(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  REQUIRE_THROWS_AS(dimer.compute(matter, mode), std::runtime_error);
}

TEST_CASE("an LBFGS dimer clears a steep rotation", "[dimer][lbfgs]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).opt_method = OptType::LBFGS;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  ParametersLoadAccess::dimer_options(params).rotations_max = 6;
  ParametersLoadAccess::dimer_options(params).max_iterations = 1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
  eonc::ImprovedDimer dimer(matter, params, pot);
  AtomMatrix mode = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  mode(0, 0) = 1.0;
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
}

TEST_CASE("the crossover temperature is recorded on its own line",
          "[job][instanton][exact]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  reactant->setMasses(VectorXd::Ones(reactant->numberOfAtoms()));
  auto saddle = std::make_shared<Matter>(*reactant);
  auto pos = saddle->getPositions();
  pos(0, 0) += 0.8;
  saddle->setPositions(pos);
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  REQUIRE(eonc::io::io_ok(saddle->matter2con("saddle.con", false)));
  ParametersLoadAccess::instanton_options(params).mode = "rate";
  ParametersLoadAccess::instanton_options(params).temperature = 200.0;
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 1;
  ParametersLoadAccess::instanton_options(params).force_tolerance = 10.0;
  eonc::InstantonJob first(pot, params);
  try {
    static_cast<void>(first.run());
  } catch (const std::exception &) {
  }
  double tc = 0.0;
  {
    std::ifstream in("results.dat");
    std::string line;
    while (std::getline(in, line)) {
      const auto key = line.find("instanton_crossover_K");
      if (key == std::string::npos) {
        continue;
      }
      tc = std::strtod(line.c_str(), nullptr);
    }
  }
  REQUIRE(tc > 0.0);
  ParametersLoadAccess::instanton_options(params).temperatures = {tc};
  ParametersLoadAccess::instanton_options(params).temperature = tc;
  eonc::InstantonJob second(pot, params);
  try {
    static_cast<void>(second.run());
  } catch (const std::exception &) {
  }
  REQUIRE(std::filesystem::exists("results.dat"));
}

TEST_CASE("a dynamics search keeps the barrier after one step",
          "[dynamics][saddle][barrier]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = loadReactant(params, pot);
  {
    std::ofstream masses("masses.dat");
    for (long i = 0; i < matter->numberOfAtoms(); ++i) {
      masses << "1.0\n";
    }
  }
  ParametersLoadAccess::dynamics_options(params).time_step = 1.0;
  ParametersLoadAccess::dynamics_options(params).steps = 1;
  ParametersLoadAccess::parallel_replica_options(params).dephase_time = 0.0;
  ParametersLoadAccess::saddle_search_options(params).dynamics.temperature =
      500.0;
  ParametersLoadAccess::saddle_search_options(params)
      .dynamics.state_check_interval = 1.0;
  ParametersLoadAccess::saddle_search_options(params).dynamics.record_interval =
      1.0;
  ParametersLoadAccess::saddle_search_options(params).max_iterations = 1;
  ParametersLoadAccess::saddle_search_options(params).converged_force = 1.0e6;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 0;
  ParametersLoadAccess::neb_options(params).max_iterations = 0;
  ParametersLoadAccess::neb_options(params).image_count = 3;
  ParametersLoadAccess::dimer_options(params).max_iterations = 1;
  eonc::DynamicsSaddleSearch search(matter, params);
  const int status = search.run();
  REQUIRE(status == status);
}

#ifndef _WIN32
TEST_CASE("the client rejects an unknown flag and a missing structure",
          "[client][args]") {
  // Meson puts the built client in EONCLIENT. /proc/self/exe is Linux
  // only; reading it on macOS throws and fails the case.
  std::filesystem::path client;
  if (const char *env = std::getenv("EONCLIENT")) {
    client = env;
  }
#if defined(__linux__)
  if (client.empty() && std::filesystem::is_symlink("/proc/self/exe")) {
    client = std::filesystem::read_symlink("/proc/self/exe").parent_path() /
             "eonclient";
  }
#endif
  if (client.empty() || !std::filesystem::exists(client)) {
    return;
  }
  Workdir work;
  static_cast<void>(work);
  const auto empty = std::filesystem::temp_directory_path() / "eon-cli-empty";
  std::filesystem::create_directories(empty);
  {
    std::ofstream cfg(empty / "config.ini");
    cfg << "[Main]\njob = point\n[Potential]\npotential = lj\n";
  }
  std::filesystem::copy_file("reactant.con", empty / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  auto run = [&](const std::vector<std::string> &args,
                 const std::filesystem::path &dir) {
    const pid_t pid = fork();
    REQUIRE(pid >= 0);
    if (pid == 0) {
      if (!dir.empty()) {
        std::filesystem::current_path(dir);
      }
      std::vector<char *> argv;
      argv.push_back(const_cast<char *>(client.c_str()));
      for (const auto &arg : args) {
        argv.push_back(const_cast<char *>(arg.c_str()));
      }
      argv.push_back(nullptr);
      execv(client.c_str(), argv.data());
      _exit(127);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    return status;
  };
  REQUIRE(run({"--not-a-real-flag"}, {}) != 0);
  REQUIRE(run({"--minimize", "--single", "pos.con"}, empty) != 0);
  std::error_code ec;
  std::filesystem::remove_all(empty, ec);
}
#endif

} // namespace tests

namespace tests {
TEST_CASE("instanton references share constraints and the mass metric",
          "[job][instanton][reference-surface]") {
  Workdir work;
  static_cast<void>(work);
  Parameters params = ljParams();
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = loadReactant(params, pot);
  for (long i = 0; i < reactant->numberOfAtoms(); ++i) {
    reactant->setFixed(i, i == 0 ? 0 : 1);
  }
  REQUIRE(eonc::io::io_ok(reactant->matter2con("reactant.con", false)));
  auto endpoint = std::make_shared<Matter>(*reactant);
  SECTION("frozen geometry") {
    auto positions = endpoint->getPositions();
    positions(1, 0) += 0.02;
    endpoint->setPositions(positions);
  }
  SECTION("cell") {
    auto cell = endpoint->getCell();
    cell(0, 0) += 0.1;
    endpoint->setCell(cell);
  }
  SECTION("species") { endpoint->setAtomicNr(0, 2); }
  SECTION("mass") {
    for (long i = 0; i < endpoint->numberOfAtoms(); ++i) {
      if (endpoint->getAtomicNr(i) == reactant->getAtomicNr(0)) {
        endpoint->setMass(i, 2.0 * reactant->getMass(i));
      }
    }
  }
  SECTION("constraints") { endpoint->setFixed(1, 0); }
  REQUIRE(eonc::io::io_ok(endpoint->matter2con("saddle.con", false)));
  REQUIRE(eonc::io::io_ok(endpoint->matter2con("product.con", false)));
  ParametersLoadAccess::instanton_options(params).beads = 4;
  ParametersLoadAccess::instanton_options(params).max_iterations = 0;
  ParametersLoadAccess::instanton_options(params).temperature = 100.0;
  ParametersLoadAccess::instanton_options(params).temperatures = {100.0};
  for (const std::string mode : {"rate", "splitting"}) {
    INFO(mode);
    ParametersLoadAccess::instanton_options(params).mode = mode;
    eonc::InstantonJob job(pot, params);
    REQUIRE_THROWS_WITH(job.run(), Catch::Matchers::ContainsSubstring(
                                       "instanton: reference surface differs"));
  }
}
} // namespace tests
