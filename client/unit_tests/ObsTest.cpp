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

#include "ObsTest.h"
#include "eon/GPRHelpers.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"
#include "eonc_test_aliases.hpp"

namespace tests {

TEST_F(ObsTest, TestMatter) {
  string confile("pos.con");
  Parameters parameters;
  ParametersLoadAccess::potential_options(parameters).potential =
      PotType::MORSE_PT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));
  auto matter = std::make_shared<Matter>(pot, parameters);
  matter->con2matter(confile);
  gpr::Observation o = eonc::helpers::eon_matter_to_init_obs(matter.get());
  const Eigen::Index n_atoms = matter->numberOfAtoms();
  const Eigen::Map<const AtomMatrix> obs_positions(o.R.data(), n_atoms, 3);
  const Eigen::Map<const AtomMatrix> obs_gradients(o.G.data(), n_atoms, 3);
  EXPECT_EQ(obs_positions, matter->getPositions())
      << "Positions do not match";
  EXPECT_EQ(-obs_gradients, matter->getForces()) << "Forces do not match";
  EXPECT_EQ(o.E[0], matter->getPotentialEnergy())
      << "Potential energy does not match";
}

} /* namespace tests */
