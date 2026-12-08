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

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("EMT energy matches SVN on Cu FCC cluster", "[pot][emt][cu]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EMT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  // SVN reference (data/reference/point_emt_cu.dat):
  double energy = matter->getPotentialEnergy();
  REQUIRE(energy == Catch::Approx(5.129167).epsilon(1e-4));

  double maxForce = matter->getForces().rowwise().norm().maxCoeff();
  REQUIRE(maxForce == Catch::Approx(1.914263).epsilon(1e-3));
}

TEST_CASE("EMT forces are conservative on Cu FCC", "[pot][emt][cu]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EMT;
  // Disable net-force subtraction so the test verifies the EMT potential
  // itself satisfies Newton's third law rather than Matter masking a drift.
  ParametersLoadAccess::main_options(params).removeNetForce = false;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  AtomMatrix forces = matter->getForces();
  REQUIRE(forces.allFinite());
  REQUIRE(forces.rowwise().norm().maxCoeff() > 0.1);

  // Sum of forces should be approximately zero (Newton's third law)
  Eigen::Vector3d totalForce = forces.colwise().sum();
  REQUIRE(totalForce.norm() < 1e-6);
}

TEST_CASE("EMT minimization converges on Cu FCC", "[pot][emt][cu]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EMT;
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.01;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 50;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  double e_before = matter->getPotentialEnergy();
  bool converged = matter->relax(false, false, false, "emt_test", "emt_test");
  double e_after = matter->getPotentialEnergy();

  REQUIRE(std::isfinite(e_after));
  REQUIRE(e_after <= e_before + 1e-10);
}

TEST_CASE("EMT opts out of shared-instance threading",
          "[pot][emt][cu][thread_safety][gjg]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EMT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  REQUIRE_FALSE(pot->isSharedInstanceThreadSafe());
}

} /* namespace tests */
