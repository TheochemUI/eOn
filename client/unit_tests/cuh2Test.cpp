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
#include "eon/ConFileIO.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"

#include <cmath>
#include <memory>
#include <string>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("CuH2 potential loads structures and returns consistent energy and "
          "forces",
          "[pot][cuh2]") {
  Parameters parameters;
  ParametersLoadAccess::potential_options(parameters).potential = PotType::CUH2;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));

  auto missing = std::make_shared<Matter>(pot, parameters);
  REQUIRE_FALSE(
      eonc::io::io_ok(missing->con2matter(std::string("nonexistent.con"))));

  auto min1 = std::make_shared<Matter>(pot, parameters);
  REQUIRE(eonc::io::io_ok(min1->con2matter(std::string("min1_0Cu.con"))));
  REQUIRE(min1->numberOfAtoms() == 218);
  REQUIRE(min1->numberOfFreeAtoms() == 2);
  REQUIRE(min1->numberOfFixedAtoms() == 216);

  const double e1 = min1->getPotentialEnergy();
  const AtomMatrix f1 = min1->getForces();
  REQUIRE(std::isfinite(e1));
  REQUIRE(f1.allFinite());
  for (long i = 0; i < min1->numberOfAtoms(); ++i) {
    if (min1->getFixed(i)) {
      REQUIRE(f1.row(i).norm() == 0.0);
    }
  }

  auto min2 = std::make_shared<Matter>(pot, parameters);
  REQUIRE(eonc::io::io_ok(min2->con2matter(std::string("min2_0Cu.con"))));
  REQUIRE(min2->numberOfAtoms() == 218);
  const double e2 = min2->getPotentialEnergy();
  const AtomMatrix f2 = min2->getForces();
  REQUIRE(std::isfinite(e2));
  REQUIRE(f2.allFinite());
  REQUIRE(e1 != e2);

  // Central finite-difference check on a displaced free H atom validates that
  // the CuH2 energy and analytic forces are live and mutually consistent.
  AtomMatrix base = min2->getPositions();
  const long hAtom = 216;
  REQUIRE_FALSE(min2->getFixed(hAtom));
  base(hAtom, 2) += 0.15;
  min2->setPositions(base);
  const AtomMatrix fDisp = min2->getForces();
  REQUIRE(fDisp.row(hAtom).norm() > 1e-3);

  constexpr double h = 1e-4;
  for (int axis = 0; axis < 3; ++axis) {
    AtomMatrix plus = base;
    plus(hAtom, axis) += h;
    min2->setPositions(plus);
    const double ePlus = min2->getPotentialEnergy();

    AtomMatrix minus = base;
    minus(hAtom, axis) -= h;
    min2->setPositions(minus);
    const double eMinus = min2->getPotentialEnergy();

    const double fFd = -(ePlus - eMinus) / (2.0 * h);
    REQUIRE(fDisp(hAtom, axis) == Catch::Approx(fFd).margin(1e-4));
  }
}

} /* namespace tests */
