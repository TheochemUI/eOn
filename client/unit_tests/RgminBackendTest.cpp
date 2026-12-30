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

} // namespace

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

namespace {

/// Starting point x0 has low energy and nonzero gradient (not converged);
/// every other trial point has high energy (rejected by energy acceptance) and
/// zero gradient (would falsely report converged if left on the objective).
class RejectedTrialObjective final : public ObjectiveFunction {
public:
  explicit RejectedTrialObjective(const Parameters &a_params)
      : ObjectiveFunction(a_params),
        m_x0(6),
        m_x(6) {
    m_x0 << 0.0, 0.0, 0.0, 1.5, 0.0, 0.0;
    m_x = m_x0;
  }
  double getEnergy() override { return atStart() ? 0.0 : 100.0; }
  VectorXd getGradient(bool) override {
    VectorXd g = VectorXd::Zero(m_x.size());
    if (atStart()) {
      g(0) = 1.0;
      g(3) = -1.0;
    }
    return g;
  }
  void setPositions(const VectorXd &a_x) override {
    m_x = a_x;
    if (!atStart()) {
      m_probedOther = true;
    }
  }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return getConvergence() < 1e-3; }
  double getConvergence() override {
    return getGradient(false).cwiseAbs().maxCoeff();
  }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  [[nodiscard]] const VectorXd &start() const { return m_x0; }
  [[nodiscard]] bool probedOther() const { return m_probedOther; }

private:
  [[nodiscard]] bool atStart() const { return (m_x - m_x0).isZero(1e-14); }
  VectorXd m_x0;
  VectorXd m_x;
  bool m_probedOther{false};
};

/// Steep 2-atom quadratic recording every geometry passed to setPositions so
/// a test can assert per-atom move caps on both trial probes and accepted
/// moves.
class SteepCappedQuadratic final : public ObjectiveFunction {
public:
  explicit SteepCappedQuadratic(const Parameters &a_params)
      : ObjectiveFunction(a_params),
        m_k(6),
        m_x(6) {
    m_k << 100.0, 100.0, 100.0, 1.0, 1.0, 1.0;
    m_x << 1.0, 0.4, -0.3, 0.2, -0.1, 0.15;
  }
  double getEnergy() override { return 0.5 * m_x.dot(m_k.cwiseProduct(m_x)); }
  VectorXd getGradient(bool) override { return m_k.cwiseProduct(m_x); }
  void setPositions(const VectorXd &a_x) override {
    m_x = a_x;
    m_visited.push_back(a_x);
  }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return getConvergence() < 1e-6; }
  double getConvergence() override {
    return getGradient(false).cwiseAbs().maxCoeff();
  }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }
  void clearVisited() { m_visited.clear(); }
  [[nodiscard]] const std::vector<VectorXd> &visited() const {
    return m_visited;
  }

private:
  VectorXd m_k;
  VectorXd m_x;
  std::vector<VectorXd> m_visited;
};

double maxAtomStep(const VectorXd &a_from, const VectorXd &a_to) {
  const VectorXd d = a_to - a_from;
  double worst = 0.0;
  for (Eigen::Index i = 0; i + 2 < d.size(); i += 3) {
    worst = std::max(worst, d.segment<3>(i).norm());
  }
  return worst;
}

} // namespace

TEST_CASE("xtsci step restores objective positions after a rejected trial",
          "[optimizer][rgmin]") {
  const std::string method = GENERATE(std::string("bb"), std::string("dogleg"));
  CAPTURE(method);
  Parameters params = ljParams(OptType::XTSCI, "eon");
  ParametersLoadAccess::optimizer_options(params).xtsci.method = method;
  ParametersLoadAccess::optimizer_options(params).xtsci.accept = "energy";
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-3;
  auto obj = std::make_shared<RejectedTrialObjective>(params);
  auto optim = eonc::helpers::create::mkOptim(obj, OptType::XTSCI, params);
  REQUIRE(dynamic_cast<XtsciOptimizer *>(optim.get()) != nullptr);

  const int done = optim->step(/*a_maxMove=*/0.2);
  REQUIRE(obj->probedOther());
  REQUIRE(done == 0);
  REQUIRE((obj->getPositions() - obj->start()).cwiseAbs().maxCoeff() == 0.0);
  REQUIRE_FALSE(obj->isConverged());
}

TEST_CASE("xtsci lbfgs obeys per-atom max_move across trials and accepted move",
          "[optimizer][rgmin]") {
  constexpr double maxMove = 0.05;
  Parameters params = ljParams(OptType::XTSCI, "eon");
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "lbfgs";
  ParametersLoadAccess::optimizer_options(params).max_move = maxMove;
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-6;
  auto obj = std::make_shared<SteepCappedQuadratic>(params);
  auto optim = eonc::helpers::create::mkOptim(obj, OptType::XTSCI, params);
  REQUIRE(dynamic_cast<XtsciOptimizer *>(optim.get()) != nullptr);

  const double e0 = obj->getEnergy();
  for (int it = 0; it < 10; ++it) {
    const VectorXd before = obj->getPositions();
    obj->clearVisited();
    const int done = optim->step(maxMove);
    const VectorXd after = obj->getPositions();
    CAPTURE(it, maxAtomStep(before, after));
    for (const VectorXd &probe : obj->visited()) {
      REQUIRE(maxAtomStep(before, probe) <= maxMove + 1e-12);
    }
    REQUIRE(maxAtomStep(before, after) <= maxMove + 1e-12);
    if (done != 0) {
      break;
    }
  }
  REQUIRE(obj->getEnergy() < e0);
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
