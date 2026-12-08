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
#include "eon/Matter.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#include "eon/PyGuard.h"
#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>

int main() {
  std::string confile("pos.con");
  auto params = std::make_shared<eonc::Parameters>();
  eonc::ensure_interpreter();
  eonc::ParametersLoadAccess::potential_options(*params).potential =
      eonc::PotType::CatLearn;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(*params));
  auto matter = std::make_unique<eonc::Matter>(pot, *params);
  matter->con2matter(confile);
  auto [energy, forces] = pot->get_ef(
      matter->getPositions(), matter->getAtomicNrs(), matter->getCell());
  std::ostringstream oss;
  oss << "Got " << energy << "\n" << forces << "\n";
  std::cout << oss.str();
  return EXIT_SUCCESS;
}
