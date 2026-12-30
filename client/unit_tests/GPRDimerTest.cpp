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
#include "eon/AtomicGPDimer.h"

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ConFileIO.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"

#include <cmath>
#include <memory>
#include <string>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("AtomicGPDimer loads saddle_search fixture and finds negative "
          "curvature",
          "[gpr][dimer][eigenmode]") {
  const std::string reactantFilename("pos.con");
  const std::string displacementFilename("displacement.con");
  const std::string modeFilename("direction.dat");

  Parameters parameters;
  REQUIRE(parameters.load("config.ini") == 0);
  // Keep the fixture directory clean during test runs.
  ParametersLoadAccess::gpr_dimer_options(parameters).debug_params.debug_level =
      0;
  ParametersLoadAccess::gpr_dimer_options(parameters)
      .debug_params.report_level = 0;

  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(parameters));
  auto initial = std::make_shared<Matter>(pot, parameters);
  auto saddle = std::make_shared<Matter>(pot, parameters);
  REQUIRE(eonc::io::io_ok(initial->con2matter(reactantFilename)));
  REQUIRE(eonc::io::io_ok(saddle->con2matter(displacementFilename)));
  REQUIRE(initial->numberOfAtoms() > 0);
  REQUIRE(saddle->numberOfAtoms() == initial->numberOfAtoms());

  const AtomMatrix mode =
      eonc::helpers::loadMode(modeFilename, initial->numberOfAtoms());
  REQUIRE(mode.rows() == initial->numberOfAtoms());
  REQUIRE(mode.cols() == 3);
  REQUIRE(mode.norm() > 0.0);

  auto minModeMethod = std::make_unique<AtomicGPDimer>(saddle, parameters, pot);
  minModeMethod->compute(saddle, mode);

  const double eigenvalue = minModeMethod->getEigenvalue();
  const AtomMatrix eigenvector = minModeMethod->getEigenvector();
  CAPTURE(eigenvalue, minModeMethod->totalForceCalls,
          minModeMethod->totalIterations);
  REQUIRE(minModeMethod->totalForceCalls > 0);
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);
  REQUIRE(eigenvector.rows() == saddle->numberOfAtoms());
  REQUIRE(eigenvector.norm() == Catch::Approx(1.0).margin(1e-6));
}

} /* namespace tests */
