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

#include "eon/Optimizer.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ConjugateGradients.h"
#include "eon/FIRE.h"
#include "eon/LBFGS.h"
#include "eon/ObjectiveFunction.h"
#include "eon/Parameters.h"
#include "eon/Quickmin.h"
#include "eon/SteepestDescent.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

/// Quadratic objective function: f(x) = 0.5 * (x[0]^2 + x[1]^2)
/// Gradient = [x[0], x[1]], minimum at origin.
class QuadraticObjectiveFunction : public ObjectiveFunction {
  VectorXd m_positions;

public:
  QuadraticObjectiveFunction(const Parameters &params)
      : ObjectiveFunction(params),
        m_positions(VectorXd::Zero(2)) {}

  double getEnergy() override { return 0.5 * m_positions.squaredNorm(); }

  VectorXd getGradient(bool /*fdstep*/ = false) override {
    // gradient of 0.5*x^2 is x, but force = -gradient
    return m_positions;
  }

  void setPositions(const VectorXd &x) override { m_positions = x; }

  VectorXd getPositions() override { return m_positions; }

  int degreesOfFreedom() override { return 2; }

  bool isConverged() override {
    return getConvergence() <
           ParametersLoadAccess::optimizer_options(params).converged_force;
  }

  double getConvergence() override { return m_positions.norm(); }

  VectorXd difference(const VectorXd &a, const VectorXd &b) override {
    return a - b;
  }
};

static Parameters makeOptParams() {
  Parameters params;
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-6;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 1000;
  ParametersLoadAccess::optimizer_options(params).time_step = 0.1;
  ParametersLoadAccess::optimizer_options(params).max_time_step = 1.0;
  ParametersLoadAccess::optimizer_options(params).lbfgs.memory = 20;
  ParametersLoadAccess::optimizer_options(params).lbfgs.auto_scale = true;
  ParametersLoadAccess::optimizer_options(params).lbfgs.inverse_curvature =
      0.01;
  ParametersLoadAccess::optimizer_options(params).lbfgs.angle_reset = true;
  ParametersLoadAccess::optimizer_options(params).lbfgs.distance_reset = true;
  ParametersLoadAccess::optimizer_options(params).sd.alpha = 0.1;
  ParametersLoadAccess::optimizer_options(params).sd.two_point = false;
  ParametersLoadAccess::optimizer_options(params).cg.no_overshooting = false;
  ParametersLoadAccess::optimizer_options(params).cg.knock_out_max_move = false;
  ParametersLoadAccess::optimizer_options(params).cg.line_search = false;
  ParametersLoadAccess::optimizer_options(params).cg.max_iter_before_reset = 0;
  ParametersLoadAccess::optimizer_options(params).cg.line_converged = 0.1;
  ParametersLoadAccess::optimizer_options(params).cg.line_search_max_iter = 5;
  ParametersLoadAccess::main_options(params).finiteDifference = 0.01;
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.bowl_breakout = false;
  return params;
}

TEST_CASE("FIRE throws when the time step collapses", "[optimizer][fire]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).time_step = 1e-7;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  FIRE opt(objf, params);
  REQUIRE_THROWS_AS(
      opt.step(ParametersLoadAccess::optimizer_options(params).max_move),
      std::runtime_error);
  try {
    opt.step(ParametersLoadAccess::optimizer_options(params).max_move);
    FAIL("expected throw");
  } catch (const std::runtime_error &e) {
    REQUIRE_THAT(std::string(e.what()),
                 Catch::Matchers::ContainsSubstring("m_dt is too small"));
  }
}

TEST_CASE("FIRE optimizer converges on quadratic", "[optimizer][fire]") {
  auto params = makeOptParams();
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  FIRE opt(objf, params);
  int status =
      opt.run(1000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 1e-4);
  CHECK(status == 1); // converged
}

TEST_CASE("LBFGS optimizer converges on quadratic", "[optimizer][lbfgs]") {
  auto params = makeOptParams();
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  LBFGS opt(objf, params);
  int status =
      opt.run(1000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.01);
  CHECK(status == 1);
}

TEST_CASE("LBFGS Zhang-Xu cautious nonmonotone converges on quadratic",
          "[optimizer][lbfgs][zhangxu]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).lbfgs.secant = "zhangxu";
  ParametersLoadAccess::optimizer_options(params).lbfgs.curvature = "cautious";
  ParametersLoadAccess::optimizer_options(params).lbfgs.accept = "nonmonotone";
  ParametersLoadAccess::optimizer_options(params).lbfgs.h0 = "adaptive";
  ParametersLoadAccess::optimizer_options(params).lbfgs.extra_updates = 1;
  ParametersLoadAccess::optimizer_options(params).lbfgs.angle_reset = false;
  ParametersLoadAccess::optimizer_options(params).lbfgs.distance_reset = false;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  LBFGS opt(objf, params);
  int status =
      opt.run(1000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.01);
  CHECK(status == 1);
}

/// Two atoms on a Lennard-Jones pair with epsilon = sigma = 1.
class LJPairObjectiveFunction : public ObjectiveFunction {
  VectorXd m_positions;

  [[nodiscard]] Eigen::Vector3d bond() const {
    return m_positions.segment<3>(0) - m_positions.segment<3>(3);
  }

public:
  LJPairObjectiveFunction(const Parameters &params, double r)
      : ObjectiveFunction(params),
        m_positions(VectorXd::Zero(6)) {
    m_positions(3) = r;
  }

  static double slope(double r) {
    return 4.0 * (-12.0 * std::pow(r, -13.0) + 6.0 * std::pow(r, -7.0));
  }
  static double curvature(double r) {
    return 4.0 * (156.0 * std::pow(r, -14.0) - 42.0 * std::pow(r, -8.0));
  }

  [[nodiscard]] double length() const { return bond().norm(); }

  double getEnergy() override {
    const double x6 = std::pow(length(), -6.0);
    return 4.0 * x6 * (x6 - 1.0);
  }

  VectorXd getGradient(bool /*fdstep*/ = false) override {
    const double r = length();
    VectorXd g(6);
    g.segment<3>(0) = slope(r) / r * bond();
    g.segment<3>(3) = -g.segment<3>(0);
    return g;
  }

  void setPositions(const VectorXd &x) override { m_positions = x; }
  VectorXd getPositions() override { return m_positions; }
  int degreesOfFreedom() override { return 6; }
  bool isConverged() override { return false; }
  double getConvergence() override { return getGradient().norm(); }
  VectorXd difference(const VectorXd &a, const VectorXd &b) override {
    return a - b;
  }
};

TEST_CASE("LBFGS angle_reset drops a step that faces away from the force",
          "[optimizer][lbfgs][angle_reset]") {
  // Past the inflection at (26/7)^(1/6) = 1.2445 the pair attracts with
  // V'' < 0, so the Newton direction of the signed pair Hessian points
  // 180 degrees away from the force and pushes the atoms apart.
  constexpr double r0 = 1.4;
  constexpr double h0 = 0.01;
  const double slope = LJPairObjectiveFunction::slope(r0);
  const double curvature = LJPairObjectiveFunction::curvature(r0);
  REQUIRE(slope > 0.0);
  REQUIRE(curvature < 0.0);

  auto params = makeOptParams();
  auto &lbfgs = ParametersLoadAccess::optimizer_options(params).lbfgs;
  lbfgs.precon = "pair_full";
  lbfgs.auto_scale = false;
  lbfgs.distance_reset = false;
  lbfgs.inverse_curvature = h0;

  // Each atom carries the force slope, so the bond changes by twice the
  // step of one atom: h0 * slope after a reset, slope / (2 |V''|) without.
  // The library adds 1e-6 max(1, mean diagonal) to the Hessian, which sets
  // the margin of the second check.
  SECTION("on: the force direction") {
    lbfgs.angle_reset = true;
    auto objf = std::make_shared<LJPairObjectiveFunction>(params, r0);
    LBFGS opt(objf, params);
    REQUIRE(opt.step(0.2) == 0);
    CHECK(objf->length() ==
          Catch::Approx(r0 - 2.0 * h0 * slope).epsilon(1e-14));
  }
  SECTION("off: the Newton direction") {
    lbfgs.angle_reset = false;
    auto objf = std::make_shared<LJPairObjectiveFunction>(params, r0);
    LBFGS opt(objf, params);
    REQUIRE(opt.step(0.2) == 0);
    CHECK(objf->length() ==
          Catch::Approx(r0 + slope / std::abs(curvature)).epsilon(1e-6));
  }
}

TEST_CASE("CG optimizer converges on quadratic", "[optimizer][cg]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).converged_force =
      1e-3; // CG needs looser tol
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  ConjugateGradients opt(objf, params);
  int status =
      opt.run(5000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.01);
  CHECK(status == 1);
}

TEST_CASE("CG with line search converges on quadratic",
          "[optimizer][cg][line_search]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-3;
  ParametersLoadAccess::optimizer_options(params).cg.line_search = true;
  ParametersLoadAccess::optimizer_options(params).cg.line_search_max_iter = 10;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  ConjugateGradients opt(objf, params);
  opt.run(5000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.1);
}

TEST_CASE("CG line search keeps a negative max move forward",
          "[optimizer][cg][line_search]") {
  auto params = makeOptParams();
  ParametersLoadAccess::saddle_search_options(params)
      .confine_positive.bowl_breakout = true;
  ParametersLoadAccess::optimizer_options(params).cg.line_search = true;
  ParametersLoadAccess::optimizer_options(params).cg.line_search_max_iter = 1;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  ConjugateGradients opt(objf, params);
  opt.step(-0.2);
  auto pos = objf->getPositions();

  REQUIRE(pos.norm() == Catch::Approx(start.norm() - 0.2).margin(1e-8));
}

TEST_CASE("CG with no_overshooting converges on quadratic",
          "[optimizer][cg][no_overshoot]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-3;
  ParametersLoadAccess::optimizer_options(params).cg.no_overshooting = true;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  ConjugateGradients opt(objf, params);
  opt.run(5000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.5);
}

TEST_CASE("Quickmin optimizer reduces energy on quadratic",
          "[optimizer][quickmin]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-2;
  ParametersLoadAccess::optimizer_options(params).time_step = 0.01;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.5;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 1.0, 0.5;
  objf->setPositions(start);

  double E_init = objf->getEnergy();
  Quickmin opt(objf, params);
  opt.run(100, ParametersLoadAccess::optimizer_options(params).max_move);
  double E_final = objf->getEnergy();

  // Quickmin should at least reduce energy, even if it doesn't converge
  // tightly on a simple quadratic (it's designed for MD, not optimization)
  REQUIRE(E_final < E_init);
}

TEST_CASE("Quickmin zero-force step stays finite", "[optimizer][quickmin]") {
  auto params = makeOptParams();
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  objf->setPositions(VectorXd::Zero(2));
  Quickmin opt(objf, params);
  REQUIRE(opt.step(ParametersLoadAccess::optimizer_options(params).max_move) ==
          1);
  REQUIRE(objf->getPositions().norm() == Catch::Approx(0.0).margin(1e-15));
}

TEST_CASE("FIRE zero-force step stays finite", "[optimizer][fire]") {
  auto params = makeOptParams();
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  objf->setPositions(VectorXd::Zero(2));
  FIRE opt(objf, params);
  REQUIRE_NOTHROW(
      opt.step(ParametersLoadAccess::optimizer_options(params).max_move));
  REQUIRE(std::isfinite(objf->getPositions().norm()));
}

TEST_CASE("SteepestDescent optimizer converges on quadratic",
          "[optimizer][sd]") {
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).converged_force = 1e-3;
  auto objf = std::make_shared<QuadraticObjectiveFunction>(params);
  VectorXd start(2);
  start << 5.0, 3.0;
  objf->setPositions(start);

  SteepestDescent opt(objf, params);
  int status =
      opt.run(5000, ParametersLoadAccess::optimizer_options(params).max_move);
  auto final_pos = objf->getPositions();

  REQUIRE(final_pos.norm() < 0.01);
  CHECK(status == 1);
}

TEST_CASE("SteepestDescent two_point falls back to sd.alpha on zero BB alpha",
          "[optimizer][sd]") {
  // Constant linear slope: dg = 0 so dot(dx, dg) == 0 -> safe_div returns 0.0.
  class LinearObjectiveFunction : public ObjectiveFunction {
    VectorXd pos;

  public:
    explicit LinearObjectiveFunction(const Parameters &p)
        : ObjectiveFunction(p),
          pos(VectorXd::Ones(3)) {}
    double getEnergy() override { return pos.sum(); }
    VectorXd getGradient(bool = false) override { return VectorXd::Ones(3); }
    void setPositions(const VectorXd &x) override { pos = x; }
    VectorXd getPositions() override { return pos; }
    int degreesOfFreedom() override { return 3; }
    bool isConverged() override { return false; }
    double getConvergence() override { return 1.0; }
    VectorXd difference(const VectorXd &a, const VectorXd &b) override {
      return a - b;
    }
  };
  auto params = makeOptParams();
  ParametersLoadAccess::optimizer_options(params).sd.two_point = true;
  ParametersLoadAccess::optimizer_options(params).sd.alpha = 0.05;
  auto objf = std::make_shared<LinearObjectiveFunction>(params);
  SteepestDescent opt(objf, params);
  opt.step(0.5);
  const VectorXd after_first = objf->getPositions();
  opt.step(0.5);
  const VectorXd after_second = objf->getPositions();
  REQUIRE((after_first - after_second).norm() > 1e-4);
}

} /* namespace tests */
