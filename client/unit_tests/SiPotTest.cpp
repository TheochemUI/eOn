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
#include <cmath>
#include <filesystem>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// Catch2 SKIP must expand in TEST_CASE body, not nested helpers.
#define SIPOT_REQUIRE_POS_CON()                                                \
  do {                                                                         \
    if (!std::filesystem::exists("pos.con")) {                                 \
      SKIP("pos.con missing (expected meson workdir systems/si_diamond)");     \
    }                                                                          \
  } while (0)

#define SIPOT_REQUIRE_LOADED(energy, name)                                     \
  do {                                                                         \
    if (!std::isfinite(energy) || std::abs(energy) < 1e-12) {                  \
      SKIP("potential " << (name)                                              \
                        << " returned no energy (fortran .so missing or "      \
                           "EON_POTENTIALS_PATH)");                            \
    }                                                                          \
  } while (0)

TEST_CASE("SW potential returns finite energy and forces on Si diamond",
          "[pot][sw][si]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::SW_SI;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  // SVN reference (data/reference/point_sw_si.dat):
  double energy = matter->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(energy, "si");
  REQUIRE(energy == Catch::Approx(-16.204955).epsilon(1e-4));

  double maxForce = matter->getForces().rowwise().norm().maxCoeff();
  REQUIRE(maxForce == Catch::Approx(0.005232).epsilon(1e-2));

  // Newton's third law (with removeNetForce disabled so Matter does not mask
  // force-sum errors by subtracting the mean force)
  Parameters rawParams = params;
  ParametersLoadAccess::main_options(rawParams).removeNetForce = false;
  auto rawMatter = std::make_shared<Matter>(pot, rawParams);
  REQUIRE(eonc::io::io_ok(rawMatter->con2matter(std::string("pos.con"))));
  AtomMatrix rawForces = rawMatter->getForces();
  REQUIRE(rawForces.rowwise().norm().maxCoeff() > 1e-4);
  Eigen::Vector3d totalF = rawForces.colwise().sum();
  REQUIRE(totalF.norm() < 1e-6);
}

TEST_CASE("Tersoff energy matches SVN on Si diamond", "[pot][tersoff][si]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential =
      PotType::TERSOFF_SI;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  // SVN reference (data/reference/point_tersoff_si.dat):
  double energy = matter->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(energy, "si");
  REQUIRE(energy == Catch::Approx(-17.440266).epsilon(1e-4));

  double maxForce = matter->getForces().rowwise().norm().maxCoeff();
  REQUIRE(maxForce == Catch::Approx(1.082719).epsilon(1e-3));
}

TEST_CASE("EDIP energy matches SVN on Si diamond", "[pot][edip][si]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::EDIP;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  // SVN reference (data/reference/point_edip.dat):
  double energy = matter->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(energy, "si");
  REQUIRE(energy == Catch::Approx(-18.838135).epsilon(1e-4));

  double maxForce = matter->getForces().rowwise().norm().maxCoeff();
  REQUIRE(maxForce == Catch::Approx(0.730971).epsilon(1e-3));
}

TEST_CASE("Lenosky energy matches SVN on Si diamond", "[pot][lenosky][si]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential =
      PotType::LENOSKY_SI;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  // SVN reference (data/reference/point_lenosky_si.dat):
  double energy = matter->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(energy, "si");
  REQUIRE(energy == Catch::Approx(-17.284558).epsilon(1e-4));

  double maxForce = matter->getForces().rowwise().norm().maxCoeff();
  REQUIRE(maxForce == Catch::Approx(0.456933).epsilon(1e-3));
}

TEST_CASE("SW and Tersoff give different energies on same Si system",
          "[pot][si]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;

  ParametersLoadAccess::potential_options(params).potential = PotType::SW_SI;
  auto pot_sw =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto m1 = std::make_shared<Matter>(pot_sw, params);
  m1->con2matter(std::string("pos.con"));
  double e_sw = m1->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(e_sw, "sw_si");

  ParametersLoadAccess::potential_options(params).potential =
      PotType::TERSOFF_SI;
  auto pot_tersoff =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto m2 = std::make_shared<Matter>(pot_tersoff, params);
  m2->con2matter(std::string("pos.con"));
  double e_tersoff = m2->getPotentialEnergy();
  SIPOT_REQUIRE_LOADED(e_tersoff, "tersoff_si");

  REQUIRE(e_sw != e_tersoff);
}

TEST_CASE("SW minimization energy matches SVN", "[pot][sw][si][minimization]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::SW_SI;
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.001;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 200;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  matter->relax(false, false, false, "sw_test", "sw_test");

  // SVN reference: minimized energy = -16.204961
  {
    double e = matter->getPotentialEnergy();
    SIPOT_REQUIRE_LOADED(e, "sw_si");
    REQUIRE(e == Catch::Approx(-16.204961).epsilon(1e-4));
  }
}

TEST_CASE("SW CG minimization matches SVN", "[pot][sw][si][minimization][cg]") {
  SIPOT_REQUIRE_POS_CON();
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::SW_SI;
  ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.001;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 200;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("pos.con"));

  matter->relax(false, false, false, "sw_cg_test", "sw_cg_test");

  // SVN reference (data/reference/minimization_sw_cg.dat):
  // energy = -16.204961, 9 force calls
  {
    double e = matter->getPotentialEnergy();
    SIPOT_REQUIRE_LOADED(e, "sw_si");
    REQUIRE(e == Catch::Approx(-16.204961).epsilon(1e-4));
  }
}

} /* namespace tests */
