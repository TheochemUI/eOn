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
#include "eon/Matter.h"
#include "eon/NudgedElasticBand.h"
#include "eon/ObjectiveFunction.h"
#include "eon/Optimizer.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#ifdef WITH_RGMIN
#include "eon/XtsciOptimizer.h"
#include <rgmin.h>
#endif

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

/// f(x) = |x|^2 / 2, optionally claiming its gradient is not the
/// derivative of its energy the way the band and min-mode objectives do.
class Quadratic final : public ObjectiveFunction {
public:
  Quadratic(const Parameters &a_params, bool a_conservative)
      : ObjectiveFunction(a_params),
        m_conservative{a_conservative},
        m_x{VectorXd::Constant(3, 1.0)} {}
  double getEnergy() override { return 0.5 * m_x.squaredNorm(); }
  VectorXd getGradient(bool) override { return m_x; }
  void setPositions(const VectorXd &a_x) override { m_x = a_x; }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return getConvergence() < 1e-6; }
  double getConvergence() override { return m_x.cwiseAbs().maxCoeff(); }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  bool gradientMatchesEnergy() const override { return m_conservative; }

private:
  bool m_conservative;
  VectorXd m_x;
};

Parameters ljParams(OptType a_method, const std::string &a_backend) {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::optimizer_options(params).method = a_method;
  ParametersLoadAccess::optimizer_options(params).backend = a_backend;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.01;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1000;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  return params;
}

/// Three images between two LJ13 structures. Atom 0 is fixed, and lies at one
/// place in all of them.
class FixedAtomBand {
public:
  explicit FixedAtomBand(Parameters a_params)
      : params{withThreeImages(std::move(a_params))},
        pot{eonc::helpers::sharePotential(
            eonc::helpers::makePotential(PotType::LJ, params))},
        band{end("reactant.con"), end("product.con"), params, pot},
        solver{eonc::helpers::create::mkOptim(
            std::make_shared<NEBObjectiveFunction>(&band, params),
            params.optimizer_options().method, params)} {}

  /// The largest move of the fixed atom in an interior image.
  [[nodiscard]] double fixedAtomMoved() const {
    double moved = 0.0;
    for (long i = 1; i <= band.numImages; ++i) {
      moved = std::max(
          moved, (band.path[static_cast<size_t>(i)]->getPositions().row(0) -
                  band.path.front()->getPositions().row(0))
                     .norm());
    }
    return moved;
  }

  Parameters params;
  std::shared_ptr<Potential> pot;
  NudgedElasticBand band;
  std::unique_ptr<Optimizer> solver;

private:
  static Parameters withThreeImages(Parameters a_params) {
    auto &options = ParametersLoadAccess::neb_options(a_params);
    options.image_count = 3;
    options.initialization.method = NEBInit::LINEAR;
    options.endpoints.minimize = false;
    options.match_endpoints = false;
    return a_params;
  }
  [[nodiscard]] std::shared_ptr<Matter> end(const std::string &a_file) const {
    auto matter = std::make_shared<Matter>(pot, params);
    matter->con2matter(a_file);
    AtomMatrix x = matter->getPositions();
    const Eigen::RowVector3d shift =
        Eigen::RowVector3d::Constant(50.0) - x.row(0);
    x.rowwise() += shift;
    matter->setPositions(x);
    matter->setFixed(0, 1);
    return matter;
  }
};

} // namespace

TEST_CASE("lbfgs_project_rigid leaves the fixed atom of a band in place",
          "[optimizer][neb][fixed_atoms]") {
#ifdef WITH_RGMIN
  const OptType method = GENERATE(OptType::LBFGS, OptType::XTSCI);
#else
  const OptType method = OptType::LBFGS;
#endif
  CAPTURE(static_cast<int>(method));
  Parameters params = ljParams(method, "eon");
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "lbfgs";
  ParametersLoadAccess::optimizer_options(params).lbfgs.project_rigid = true;
  FixedAtomBand band(params);
  const AtomMatrix before = band.band.path[2]->getPositions();
  for (int step = 0; step < 3; ++step) {
    REQUIRE(band.solver->step(0.1) == 0);
  }
  CHECK(band.fixedAtomMoved() == 0.0);
  CHECK((band.band.path[2]->getPositions() - before).norm() > 1.0e-3);
}

TEST_CASE("lbfgs_project_rigid relaxes a cluster around a fixed atom",
          "[optimizer][minimization][fixed_atoms]") {
#ifdef WITH_RGMIN
  const auto backend = GENERATE(as<std::string>{}, "eon", "rgmin");
#else
  const std::string backend = "eon";
#endif
  CAPTURE(backend);
  Parameters params = ljParams(OptType::LBFGS, backend);
  ParametersLoadAccess::optimizer_options(params).lbfgs.project_rigid = true;
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(lj, params);
  matter.con2matter(std::string("reactant.con"));
  const double eMin = matter.getPotentialEnergy();
  AtomMatrix pos = matter.getPositions();
  pos(0, 0) += 0.3;
  matter.setPositions(pos);
  matter.setFixed(0, 1);
  const AtomMatrix start = matter.getPositions();
  // The free atoms have to follow the fixed one as a whole.
  CHECK(matter.relax(/*quiet=*/true));
  CHECK(matter.maxForce() < 0.01);
  CHECK(matter.getPotentialEnergy() == Catch::Approx(eMin).margin(0.01));
  CHECK((matter.getPositions().row(0) - start.row(0)).norm() == 0.0);
}

TEST_CASE("opt_backend picks the rgmin method for each eOn optimizer",
          "[optimizer][rgmin]") {
  Parameters params;
  const Quadratic objf(params, true);
  for (OptType method : {OptType::LBFGS, OptType::FIRE, OptType::CG,
                         OptType::SD, OptType::QM, OptType::XTSCI}) {
    CAPTURE(static_cast<int>(method));
    REQUIRE_FALSE(eonc::helpers::create::rgminMethodFor(objf, method, params));
  }
  ParametersLoadAccess::optimizer_options(params).backend = "rgmin";
  using eonc::helpers::create::rgminMethodFor;
  REQUIRE(rgminMethodFor(objf, OptType::LBFGS, params) == "lbfgs");
  REQUIRE(rgminMethodFor(objf, OptType::FIRE, params) == "fire");
  REQUIRE(rgminMethodFor(objf, OptType::CG, params) == "polak_ribiere");
  REQUIRE(rgminMethodFor(objf, OptType::SD, params) == "steepest");
  REQUIRE(rgminMethodFor(objf, OptType::QM, params) == "quickmin");
  // opt_method = xtsci already names its rgmin method in [Xtsci] method.
  REQUIRE_FALSE(rgminMethodFor(objf, OptType::XTSCI, params));
}

TEST_CASE("opt_backend = rgmin leaves non-conservative objectives in eOn",
          "[optimizer][rgmin]") {
  Parameters params = ljParams(OptType::LBFGS, "rgmin");
  auto band = std::make_shared<Quadratic>(params, false);
  REQUIRE_FALSE(
      eonc::helpers::create::rgminMethodFor(*band, OptType::LBFGS, params));
  auto optim = eonc::helpers::create::mkOptim(band, OptType::LBFGS, params);
  REQUIRE(optim != nullptr);
#ifdef WITH_RGMIN
  REQUIRE(dynamic_cast<XtsciOptimizer *>(optim.get()) == nullptr);
#endif
}

#ifdef WITH_RGMIN

namespace {

/// The force -k_i x_i with a counter in place of an energy, as the projected
/// force of a band has no potential. The counter rises with every force call,
/// so a test of the energy refuses every step.
class ForceOnly final : public ObjectiveFunction {
public:
  explicit ForceOnly(const Parameters &a_params)
      : ObjectiveFunction(a_params),
        m_k(6),
        m_x(6) {
    m_k << 1.0, 3.0, 7.0, 15.0, 28.0, 40.0;
    m_x << 1.4, -1.2, 1.0, -0.8, 0.6, 0.4;
  }
  double getEnergy() override {
    evaluate();
    return static_cast<double>(m_calls);
  }
  VectorXd getGradient(bool) override {
    evaluate();
    return m_g;
  }
  void setPositions(const VectorXd &a_x) override {
    m_x = a_x;
    m_fresh = false;
  }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  // A tenth of [Optimizer] converged_force in ljParams: a band and an IDPP
  // path have a tolerance of their own, and the solver has to go on to it.
  bool isConverged() override { return getConvergence() < 1e-3; }
  double getConvergence() override {
    return getGradient(false).cwiseAbs().maxCoeff();
  }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  bool gradientMatchesEnergy() const override { return false; }
  bool supportsFiniteDifferenceCurvature() const override { return false; }
  [[nodiscard]] int forceCalls() const { return m_calls; }

private:
  void evaluate() {
    if (!m_fresh) {
      m_g = m_k.cwiseProduct(m_x);
      m_fresh = true;
      ++m_calls;
    }
  }
  VectorXd m_k;
  VectorXd m_x;
  VectorXd m_g;
  bool m_fresh{false};
  int m_calls{0};
};

} // namespace

TEST_CASE("the rgmin L-BFGS steps a force without an energy as eOn's does",
          "[optimizer][rgmin]") {
  Parameters params = ljParams(OptType::LBFGS, "eon");
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "lbfgs";
  // eOn keeps no more pairs than there are coordinates.
  ParametersLoadAccess::optimizer_options(params).lbfgs.memory = 5;
  constexpr double maxMove = 0.2;
  constexpr int most = 200;
  auto own = std::make_shared<ForceOnly>(params);
  auto lib = std::make_shared<ForceOnly>(params);
  auto ownSolver = eonc::helpers::create::mkOptim(own, OptType::LBFGS, params);
  auto libSolver = eonc::helpers::create::mkOptim(lib, OptType::XTSCI, params);
  REQUIRE(dynamic_cast<XtsciOptimizer *>(libSolver.get()) != nullptr);

  int steps = 0;
  int done = 0;
  double apart = 0.0;
  while (done == 0 && steps < most) {
    ++steps;
    done = ownSolver->step(maxMove);
    REQUIRE(libSolver->step(maxMove) == done);
    apart = std::max(
        apart,
        (own->getPositions() - lib->getPositions()).cwiseAbs().maxCoeff());
  }
  // The two do the same arithmetic in another order. To first order a step
  // adds the rounding error of a position, eps * 1.4, which the ratio of the
  // force constants can amplify, and the steps add up: 4e-13 here.
  const double rounding =
      steps * 40.0 * std::numeric_limits<double>::epsilon() * 1.4;
  CAPTURE(steps, apart, rounding, own->forceCalls(), lib->forceCalls());
  REQUIRE(done == 1);
  CHECK(apart < rounding);
  CHECK(own->forceCalls() == steps + 1);
  CHECK(lib->forceCalls() == steps + 1);

  // run() takes the same steps. It hands an energy to rgmin's own loop.
  auto whole = std::make_shared<ForceOnly>(params);
  auto wholeSolver =
      eonc::helpers::create::mkOptim(whole, OptType::XTSCI, params);
  CHECK(wholeSolver->run(most, maxMove) == 1);
  CHECK(whole->forceCalls() == steps + 1);
}

TEST_CASE("opt_backend = rgmin relaxes a displaced LJ cluster",
          "[optimizer][rgmin][minimization]") {
  const auto [method, token] =
      GENERATE(std::pair{OptType::LBFGS, std::string("lbfgs")},
               std::pair{OptType::FIRE, std::string("fire")},
               std::pair{OptType::CG, std::string("polak_ribiere")});
  CAPTURE(token);
  Parameters params = ljParams(method, "rgmin");
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto pot = std::make_shared<eonc::helpers::test::CountingPotential>(lj);
  Matter matter(pot, params);
  matter.con2matter(std::string("reactant.con"));
  const double eMin = matter.getPotentialEnergy();
  auto pos = matter.getPositions();
  pos(0, 0) += 0.3;
  pos(3, 1) -= 0.2;
  matter.setPositions(pos);
  const double eDisplaced = matter.getPotentialEnergy();
  REQUIRE(eDisplaced > eMin);

  auto optim = eonc::helpers::create::mkOptim(
      std::make_shared<Quadratic>(params, true), method, params);
  auto *rgmin = dynamic_cast<XtsciOptimizer *>(optim.get());
  REQUIRE(rgmin != nullptr);
  REQUIRE(rgmin->method() == token);

  const size_t counterBefore = pot->forceCallCounter;
  const size_t kernelBefore = pot->kernelCalls;
  REQUIRE(matter.relax(/*quiet=*/true));
  const size_t counted = pot->forceCallCounter - counterBefore;
  const size_t kernel = pot->kernelCalls - kernelBefore;
  CAPTURE(counted, kernel);
  REQUIRE(kernel > 0);
  REQUIRE(counted == kernel);
  REQUIRE(matter.maxForce() < 0.01);
  REQUIRE(matter.getPotentialEnergy() == Catch::Approx(eMin).margin(0.01));
}

#if RGMIN_ABI_VERSION_MINOR >= 32

namespace {

// fcc Pt, 3 x 3 x 3 cells, one vacancy, every atom pushed off its site.
void rattledPtVacancy(Matter &matter) {
  const double a0 = 2.744 * std::sqrt(2.0);
  const double base[4][3] = {
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  std::vector<Eigen::RowVector3d> sites;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      for (int k = 0; k < 3; ++k) {
        for (const auto &b : base) {
          sites.emplace_back((i + b[0]) * a0, (j + b[1]) * a0, (k + b[2]) * a0);
        }
      }
    }
  }
  sites.erase(sites.begin());
  const auto n = static_cast<long>(sites.size());
  matter.resize(n);
  AtomMatrix x(n, 3);
  for (long i = 0; i < n; ++i) {
    matter.setAtomicNr(i, 78);
    for (int c = 0; c < 3; ++c) {
      x(i, c) = sites[static_cast<size_t>(i)](c) +
                0.1 * std::sin(1.7 * static_cast<double>(3 * i + c) + 0.3);
    }
  }
  matter.setCell(Matrix3d::Identity() * 3.0 * a0);
  matter.setPeriodic(true);
  matter.setPositions(x);
}

struct Relaxed {
  bool converged;
  double energy;
  size_t counted;
  size_t kernel;
};

Relaxed relaxPt(const std::string &a_precon) {
  Parameters params = ljParams(OptType::LBFGS, "rgmin");
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  ParametersLoadAccess::optimizer_options(params).xtsci.precon = a_precon;
  auto morse = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::MORSE_PT, params));
  auto pot = std::make_shared<eonc::helpers::test::CountingPotential>(morse);
  Matter matter(pot, params);
  rattledPtVacancy(matter);
  const size_t counterBefore = pot->forceCallCounter;
  const size_t kernelBefore = pot->kernelCalls;
  const bool ok = matter.relax(/*quiet=*/true);
  return {ok && matter.maxForce() < 0.01, matter.getPotentialEnergy(),
          pot->forceCallCounter - counterBefore,
          pot->kernelCalls - kernelBefore};
}

} // namespace

TEST_CASE("Xtsci.precon = rgmin_exp relaxes a periodic Pt vacancy cell",
          "[optimizer][rgmin][minimization][precon]") {
  const Relaxed plain = relaxPt("none");
  const Relaxed exp = relaxPt("rgmin_exp");
  CAPTURE(plain.counted, exp.counted, plain.energy, exp.energy);
  REQUIRE(plain.converged);
  REQUIRE(exp.converged);
  REQUIRE(exp.kernel > 0);
  REQUIRE(exp.counted == exp.kernel);
  REQUIRE(exp.energy == Catch::Approx(plain.energy).margin(1.0e-3));
  REQUIRE(exp.counted < plain.counted);
}

TEST_CASE("Xtsci.precon = rgmin_exp refuses a host Hessian step",
          "[optimizer][rgmin][precon]") {
  Parameters params = ljParams(OptType::LBFGS, "rgmin");
  ParametersLoadAccess::optimizer_options(params).xtsci.precon = "rgmin_exp";
  ParametersLoadAccess::optimizer_options(params).xtsci.qn_step = "newton";
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(lj, params);
  matter.con2matter(std::string("reactant.con"));
  REQUIRE_THROWS_AS(matter.relax(/*quiet=*/true), std::invalid_argument);
}

#endif

namespace {

/// Four atoms, each on a spring of its own to a point in space. The force has
/// a net push and a net torque, so only the manifold can hold the frame.
class Tethered final : public ObjectiveFunction {
public:
  Tethered(const Parameters &a_params, VectorXd a_masses)
      : ObjectiveFunction(a_params),
        m_masses{std::move(a_masses)},
        m_x(12),
        m_anchor(12),
        m_k(12) {
    m_x << 0.0, 0.0, 0.0, 1.1, 0.1, -0.2, 0.2, 1.3, 0.1, -0.1, 0.3, 1.2;
    m_anchor << 0.2, -0.1, 0.3, 1.5, 0.4, 0.1, 0.1, 1.9, -0.3, 0.5, 0.2, 1.6;
    m_k << 4.0, 4.0, 4.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0;
  }
  double getEnergy() override {
    return 0.5 * m_k.dot((m_x - m_anchor).cwiseAbs2());
  }
  VectorXd getGradient(bool) override {
    return m_k.cwiseProduct(m_x - m_anchor);
  }
  void setPositions(const VectorXd &a_x) override { m_x = a_x; }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return false; }
  double getConvergence() override {
    return getGradient(false).cwiseAbs().maxCoeff();
  }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  VectorXd getMasses() const override { return m_masses; }

private:
  VectorXd m_masses;
  VectorXd m_x;
  VectorXd m_anchor;
  VectorXd m_k;
};

Parameters manifoldParams(const std::string &a_method,
                          const std::string &a_manifold) {
  Parameters params = ljParams(OptType::XTSCI, "eon");
  auto &xtsci = ParametersLoadAccess::optimizer_options(params).xtsci;
  xtsci.method = a_method;
  xtsci.manifold = a_manifold;
  return params;
}

VectorXd unequalMasses() {
  VectorXd masses(4);
  masses << 16.0, 1.0, 2.0, 12.0;
  return masses;
}

} // namespace

TEST_CASE("a rigid manifold refuses a structure with a fixed atom",
          "[optimizer][rgmin][manifold]") {
  const auto manifold = GENERATE(as<std::string>{}, "rigid_quotient", "sella",
                                 "mw_rigid", "eckart", "irc");
  const bool oneAxis = GENERATE(false, true);
  CAPTURE(manifold, oneAxis);
  Parameters params = ljParams(OptType::LBFGS, "rgmin");
  ParametersLoadAccess::optimizer_options(params).xtsci.manifold = manifold;
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(lj, params);
  matter.con2matter(std::string("reactant.con"));
  auto pos = matter.getPositions();
  pos(0, 0) += 0.3;
  matter.setPositions(pos);
  matter.setFixedMask(0, {!oneAxis, !oneAxis, true});
  const AtomMatrix before = matter.getPositions();
  CHECK_THROWS_WITH(static_cast<void>(matter.relax(/*quiet=*/true)),
                    Catch::Matchers::ContainsSubstring("fixed atom"));
  CHECK((matter.getPositions() - before).norm() == 0.0);

  // With every atom free the same manifold relaxes the cluster.
  matter.setFixed(0, 0);
  CHECK(matter.relax(/*quiet=*/true));
}

TEST_CASE("a rigid manifold refuses a band with a fixed atom",
          "[optimizer][rgmin][manifold][neb]") {
  const auto manifold = GENERATE(as<std::string>{}, "rigid_quotient", "sella",
                                 "mw_rigid", "eckart", "irc");
  FixedAtomBand band(manifoldParams("lbfgs", manifold));
  CHECK_THROWS_WITH(static_cast<void>(band.solver->step(0.1)),
                    Catch::Matchers::ContainsSubstring("fixed atom"));
  // The refused session is not kept half configured for the next step.
  CHECK_THROWS_WITH(static_cast<void>(band.solver->step(0.1)),
                    Catch::Matchers::ContainsSubstring("fixed atom"));
  CAPTURE(manifold);
  CHECK(band.fixedAtomMoved() == 0.0);
}

TEST_CASE("a mass-weighted manifold wants the mass of every atom",
          "[optimizer][rgmin][manifold]") {
  const auto manifold =
      GENERATE(as<std::string>{}, "mw_rigid", "eckart", "irc");
  CAPTURE(manifold);
  const Parameters params = manifoldParams("lbfgs", manifold);
  auto fewer = std::make_shared<Tethered>(params, unequalMasses().head(3));
  auto solver = eonc::helpers::create::mkOptim(fewer, OptType::XTSCI, params);
  const VectorXd before = fewer->getPositions();
  for (int attempt = 0; attempt < 2; ++attempt) {
    CAPTURE(attempt);
    CHECK_THROWS_WITH(
        static_cast<void>(solver->step(0.1)),
        Catch::Matchers::ContainsSubstring("3 masses for 12 coordinates"));
  }
  CHECK((fewer->getPositions() - before).norm() == 0.0);

  VectorXd none = unequalMasses();
  none(2) = 0.0;
  auto massless = std::make_shared<Tethered>(params, none);
  auto refused =
      eonc::helpers::create::mkOptim(massless, OptType::XTSCI, params);
  CHECK_THROWS_WITH(static_cast<void>(refused->step(0.1)),
                    Catch::Matchers::ContainsSubstring("positive mass"));
}

TEST_CASE("a mass-weighted step holds the centre of mass and the frame",
          "[optimizer][rgmin][manifold]") {
  const auto manifold =
      GENERATE(as<std::string>{}, "mw_rigid", "eckart", "irc");
  const auto method =
      GENERATE(as<std::string>{}, "steepest", "lbfgs", "polak_ribiere", "fire");
  constexpr double maxMove = 0.1;
  const Parameters params = manifoldParams(method, manifold);
  const VectorXd masses = unequalMasses();
  auto objf = std::make_shared<Tethered>(params, masses);
  auto solver = eonc::helpers::create::mkOptim(objf, OptType::XTSCI, params);
  const AtomMatrix start = AtomMatrix::Map(objf->getPositions().data(), 4, 3);
  static_cast<void>(solver->step(maxMove));
  const AtomMatrix move =
      AtomMatrix::Map(objf->getPositions().data(), 4, 3) - start;

  // Eckart, Phys. Rev. 47, 552 (1935): a step without a net translation and
  // rotation has sum m dx = 0 and sum m x cross dx = 0.
  const Eigen::RowVector3d centre = (masses.transpose() * start) / masses.sum();
  Eigen::RowVector3d momentum = Eigen::RowVector3d::Zero();
  Eigen::RowVector3d angular = Eigen::RowVector3d::Zero();
  double reach = 0.0;
  for (int atom = 0; atom < 4; ++atom) {
    const Eigen::RowVector3d arm = start.row(atom) - centre;
    reach = std::max(reach, arm.norm());
    momentum += masses(atom) * move.row(atom);
    angular += masses(atom) * arm.cross(Eigen::RowVector3d(move.row(atom)));
  }
  // Scaling to q, adding the step and scaling back round a coordinate of atom
  // i by at most 2 eps |x|, which the sum weighs with m_i on three axes.
  const double rounding =
      4.0 * std::numeric_limits<double>::epsilon() * masses.sum() *
      AtomMatrix::Map(objf->getPositions().data(), 4, 3).cwiseAbs().maxCoeff();
  CAPTURE(manifold, method, move.norm(), momentum.norm(), angular.norm(),
          rounding);
  REQUIRE(move.norm() > 1.0e-3);
  CHECK(move.rowwise().norm().maxCoeff() <= maxMove + rounding);
  CHECK(momentum.norm() < rounding);
  CHECK(angular.norm() < rounding * reach);
}

TEST_CASE("equal masses step a mass-weighted manifold as rigid_quotient",
          "[optimizer][rgmin][manifold]") {
  const auto method =
      GENERATE(as<std::string>{}, "steepest", "lbfgs", "polak_ribiere", "fire");
  constexpr double maxMove = 0.1;
  const VectorXd twelve = VectorXd::Constant(4, 12.0);
  Parameters weightedParams = manifoldParams(method, "mw_rigid");
  Parameters plainParams = manifoldParams(method, "rigid_quotient");
  // Only the Cartesian session stops at its force gate.
  for (Parameters *params : {&weightedParams, &plainParams}) {
    ParametersLoadAccess::optimizer_options(*params).converged_force = 1.0e-14;
  }
  auto weighted = std::make_shared<Tethered>(weightedParams, twelve);
  auto plain = std::make_shared<Tethered>(plainParams, twelve);
  auto weightedSolver =
      eonc::helpers::create::mkOptim(weighted, OptType::XTSCI, weightedParams);
  auto plainSolver =
      eonc::helpers::create::mkOptim(plain, OptType::XTSCI, plainParams);
  constexpr int steps = 10;
  double apart = 0.0;
  for (int step = 0; step < steps; ++step) {
    static_cast<void>(weightedSolver->step(maxMove));
    static_cast<void>(plainSolver->step(maxMove));
    apart = std::max(apart, (weighted->getPositions() - plain->getPositions())
                                .cwiseAbs()
                                .maxCoeff());
  }
  // The two sessions may differ by their rounding, at most 2 eps |x| in each
  // step. The stiffest spring is four times the softest, and so much can the
  // later steps enlarge it.
  const double rounding = steps * 4.0 * 2.0 *
                          std::numeric_limits<double>::epsilon() *
                          plain->getPositions().cwiseAbs().maxCoeff();
  CAPTURE(method, apart, rounding);
  CHECK(apart <= rounding);
}

TEST_CASE("a mass-weighted manifold relaxes a cluster of unequal masses",
          "[optimizer][rgmin][minimization][manifold]") {
  const auto manifold =
      GENERATE(as<std::string>{}, "mw_rigid", "eckart", "irc");
  const OptType method = GENERATE(OptType::LBFGS, OptType::FIRE, OptType::CG);
  Parameters params = ljParams(method, "rgmin");
  ParametersLoadAccess::optimizer_options(params).xtsci.manifold = manifold;
  auto lj = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto pot = std::make_shared<eonc::helpers::test::CountingPotential>(lj);
  Matter matter(pot, params);
  matter.con2matter(std::string("reactant.con"));
  matter.setPeriodic(false);
  for (long atom = 0; atom < matter.numberOfAtoms(); ++atom) {
    matter.setMass(atom, atom % 3 == 0 ? 16.0 : 1.0);
  }
  const double eMin = matter.getPotentialEnergy();
  auto pos = matter.getPositions();
  pos(0, 0) += 0.3;
  pos(3, 1) -= 0.2;
  matter.setPositions(pos);
  const VectorXd masses = matter.getMasses();
  const auto centre = [&] {
    return Eigen::RowVector3d((masses.transpose() * matter.getPositions()) /
                              masses.sum());
  };
  const Eigen::RowVector3d before = centre();

  const size_t counterBefore = pot->forceCallCounter;
  const size_t kernelBefore = pot->kernelCalls;
  const bool relaxed = matter.relax(/*quiet=*/true);
  const size_t counted = pot->forceCallCounter - counterBefore;
  const size_t kernel = pot->kernelCalls - kernelBefore;
  const double drift = (centre() - before).norm();
  // A step takes a force call and rounds each coordinate by at most
  // 2 eps |x|, on three axes.
  const double rounding = 4.0 * static_cast<double>(counted) *
                          std::numeric_limits<double>::epsilon() *
                          matter.getPositions().cwiseAbs().maxCoeff();
  CAPTURE(manifold, static_cast<int>(method), counted, kernel, drift, rounding);
  REQUIRE(relaxed);
  CHECK(counted == kernel);
  CHECK(matter.maxForce() < 0.01);
  CHECK(matter.getPotentialEnergy() == Catch::Approx(eMin).margin(0.01));
  CHECK(drift < rounding);
}

namespace {

/// x.A x / 2. On the unit sphere its minimum is half the lowest eigenvalue.
class Rayleigh final : public ObjectiveFunction {
public:
  explicit Rayleigh(const Parameters &a_params)
      : ObjectiveFunction(a_params),
        m_a(4, 4),
        m_x(4) {
    m_a << 4.0, 1.0, 0.0, 0.5, //
        1.0, 3.0, 0.7, 0.0,    //
        0.0, 0.7, 2.0, 0.3,    //
        0.5, 0.0, 0.3, 5.0;
    m_x << 0.5, 0.5, 0.5, 0.5;
  }
  double getEnergy() override { return 0.5 * m_x.dot(m_a * m_x); }
  VectorXd getGradient(bool) override { return m_a * m_x; }
  void setPositions(const VectorXd &a_x) override { m_x = a_x; }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return getConvergence() < tolerance; }
  double getConvergence() override {
    const VectorXd g = m_a * m_x;
    return (g - g.dot(m_x) * m_x).norm();
  }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  /// In ascending order.
  [[nodiscard]] VectorXd eigenvalues() const {
    return Eigen::SelfAdjointEigenSolver<MatrixXd>(m_a).eigenvalues();
  }

  static constexpr double tolerance = 1.0e-6;

private:
  MatrixXd m_a;
  VectorXd m_x;
};

} // namespace

TEST_CASE("a complete minimization keeps to its manifold",
          "[optimizer][rgmin][manifold]") {
  const auto method = GENERATE(as<std::string>{}, "steepest", "lbfgs");
  CAPTURE(method);
  Parameters params = manifoldParams(method, "sphere");
  ParametersLoadAccess::optimizer_options(params).converged_force = 1.0e-8;
  auto objf = std::make_shared<Rayleigh>(params);
  auto solver = eonc::helpers::create::mkOptim(objf, OptType::XTSCI, params);
  CHECK(solver->run(500, 0.2) == 1);
  // A vector of four that is divided by its norm is a unit vector up to a few
  // roundings. A step off the sphere shortens it by far more.
  CHECK(std::abs(objf->getPositions().norm() - 1.0) <
        8.0 * std::numeric_limits<double>::epsilon());
  // A residual r leaves the Rayleigh quotient at most r^2 / gap above the
  // lowest eigenvalue, where gap is its distance from the second one.
  const VectorXd levels = objf->eigenvalues();
  const double above = objf->getEnergy() - 0.5 * levels(0);
  CAPTURE(above);
  CHECK(above <
        Rayleigh::tolerance * Rayleigh::tolerance / (levels(1) - levels(0)));
}

TEST_CASE("opt_method = xtsci still reads [Xtsci] method",
          "[optimizer][rgmin]") {
  Parameters params = ljParams(OptType::XTSCI, "eon");
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "fire";
  auto optim = eonc::helpers::create::mkOptim(
      std::make_shared<Quadratic>(params, true), OptType::XTSCI, params);
  auto *rgmin = dynamic_cast<XtsciOptimizer *>(optim.get());
  REQUIRE(rgmin != nullptr);
  REQUIRE(rgmin->method() == "fire");
}

#else

TEST_CASE("opt_backend = rgmin without rgmin names the build option",
          "[optimizer][rgmin]") {
  Parameters params = ljParams(OptType::LBFGS, "rgmin");
  try {
    static_cast<void>(eonc::helpers::create::mkOptim(
        std::make_shared<Quadratic>(params, true), OptType::LBFGS, params));
    FAIL("mkOptim accepted opt_backend = rgmin without rgmin");
  } catch (const std::runtime_error &e) {
    REQUIRE(std::string(e.what()).find("-Dwith_rgmin") != std::string::npos);
  }
}

#endif

} // namespace tests
