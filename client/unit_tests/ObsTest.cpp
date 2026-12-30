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
#include "eon/GPRHelpers.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"
#include "eonc_test_aliases.hpp"

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("eon_matter_to_init_obs copies positions, negative forces, and "
          "energy",
          "[gpr][obs]") {
  const std::string confile("pos.con");
  Parameters parameters;
  ParametersLoadAccess::potential_options(parameters).potential =
      PotType::MORSE_PT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));
  auto matter = std::make_shared<Matter>(pot, parameters);
  REQUIRE(eonc::io::io_ok(matter->con2matter(confile)));
  gpr::Observation o = eonc::helpers::eon_matter_to_init_obs(matter.get());
  const Eigen::Index n_atoms = matter->numberOfAtoms();
  REQUIRE(n_atoms > 0);
  REQUIRE(o.R.rows() == 1);
  REQUIRE(o.R.cols() == 3 * n_atoms);
  REQUIRE(o.G.rows() == 1);
  REQUIRE(o.G.cols() == 3 * n_atoms);
  REQUIRE(o.E.rows() == 1);
  REQUIRE(o.E.cols() == 1);
  const Eigen::Map<const AtomMatrix> obs_positions(o.R.data(), n_atoms, 3);
  const Eigen::Map<const AtomMatrix> obs_gradients(o.G.data(), n_atoms, 3);
  REQUIRE((obs_positions == matter->getPositions()));
  REQUIRE((-obs_gradients == matter->getForces()));
  REQUIRE(o.E(0, 0) == matter->getPotentialEnergy());
}

} /* namespace tests */
