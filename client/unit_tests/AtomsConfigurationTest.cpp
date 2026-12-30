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

// Before TestUtils.hpp: that header does `using namespace eonc`, and the GP
// headers call ::log. After the using-directive, log is also eonc::log.
#include "eon/GPRHelpers.h"
#include "subprojects/gpr_optim/data_types/EigenHelpers.h"

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ConFileIO.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"

#include <memory>
#include <stdexcept>
#include <string>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("eon_matter_to_atmconf converts fixed/free flags and positions",
          "[gpr][atoms_configuration]") {
  Parameters parameters;
  ParametersLoadAccess::potential_options(parameters).potential =
      PotType::MORSE_PT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));
  auto matter = std::make_shared<Matter>(pot, parameters);
  REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("pos.con"))));
  REQUIRE(matter->numberOfAtoms() > 0);
  REQUIRE(matter->numberOfFixedAtoms() > 0);
  REQUIRE(matter->numberOfFreeAtoms() > 0);

  gpr::AtomsConfiguration a =
      eonc::helpers::eon_matter_to_atmconf(matter.get());
  REQUIRE(static_cast<long>(a.is_frozen.size()) == matter->numberOfAtoms());
  REQUIRE(static_cast<long>(a.positions.size()) == 3 * matter->numberOfAtoms());

  long nFixed = 0;
  long nFree = 0;
  for (long i = 0; i < matter->numberOfAtoms(); ++i) {
    if (a.is_frozen(0, i) == FROZEN_ATOM) {
      ++nFixed;
    } else if (a.is_frozen(0, i) == MOVING_ATOM) {
      ++nFree;
    } else {
      FAIL("Unexpected is_frozen flag value");
    }
  }
  REQUIRE(nFixed == matter->numberOfFixedAtoms());
  REQUIRE(nFree == matter->numberOfFreeAtoms());
  REQUIRE(static_cast<long>(a.countMovingAtoms()) ==
          matter->numberOfFreeAtoms());
  REQUIRE(static_cast<long>(a.atoms_mov.positions.size()) ==
          3 * matter->numberOfFreeAtoms());
  REQUIRE(static_cast<long>(a.atoms_froz_inactive.positions.size()) ==
          3 * matter->numberOfFixedAtoms());

  for (long i = 0; i < matter->numberOfAtoms(); ++i) {
    const auto atomPos = gpr::coord::at(a.positions, i);
    for (int dim = 0; dim < 3; ++dim) {
      REQUIRE(atomPos(dim) == matter->getPosition(i, dim));
      REQUIRE(a.positions(0, 3 * i + dim) == matter->getPosition(i, dim));
    }
  }
}

TEST_CASE("eon_matter_to_atmconf rejects null Matter and all-frozen Matter",
          "[gpr][atoms_configuration]") {
  REQUIRE_THROWS_AS(eonc::helpers::eon_matter_to_atmconf(nullptr),
                    std::invalid_argument);

  Parameters parameters;
  ParametersLoadAccess::potential_options(parameters).potential = PotType::LJ;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));
  auto matter = std::make_shared<Matter>(pot, parameters);
  matter->resize(2);
  matter->setAtomicNr(0, 18);
  matter->setAtomicNr(1, 18);
  matter->setFixed(0, true);
  matter->setFixed(1, true);
  REQUIRE_THROWS_AS(eonc::helpers::eon_matter_to_atmconf(matter.get()),
                    std::runtime_error);
}

} /* namespace tests */
