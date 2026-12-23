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

/// Unit tests for NEB subsystem components: tangent, force projection,
/// spring forces, and spline extrema finding.

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Eigen.h"
#include "eon/HelperFunctions.h"
#include "eon/NEBForceProjection.h"
#include "eon/NEBOcinebController.h"
#include "eon/NEBProjection.h"
#include "eon/NEBSplineExtrema.h"
#include "eon/NEBSpringForce.h"
#include "eon/NEBTangent.h"
#include <cmath>

#include <cmath>
#include <memory>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// ---------------------------------------------------------------------------
// Helper: build a 3-atom AtomMatrix from a flat initializer
// ---------------------------------------------------------------------------
static AtomMatrix make3(std::initializer_list<double> vals) {
  AtomMatrix m(3, 3);
  auto it = vals.begin();
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c)
      m(r, c) = *it++;
  return m;
}

// ===== SimpleTangent =======================================================

TEST_CASE("SimpleTangent: normalized central difference R(i+1)-R(i-1)",
          "[neb]") {
  // posDiffNext = R(i+1) - R(i), posDiffPrev = R(i) - R(i-1)
  // Central difference is posDiffNext + posDiffPrev = R(i+1) - R(i-1).
  AtomMatrix diffNext = make3({1, 0, 0, 1, 0, 0, 1, 0, 0});
  AtomMatrix diffPrev = make3({0, 1, 0, 0, 1, 0, 0, 1, 0});

  eonc::neb::SimpleTangent strat;
  AtomMatrix tang = strat.compute(diffNext, diffPrev, 0.0, 0.0, 0.0);

  REQUIRE(tang.norm() == Catch::Approx(1.0).epsilon(1e-12));
  AtomMatrix expected = (diffNext + diffPrev).normalized();
  REQUIRE_THAT(tang, eonc::helpers::test::IsApprox(expected, 1e-12));
}

TEST_CASE("SimpleTangent: ignores energies but uses both neighbors", "[neb]") {
  AtomMatrix diffNext = make3({0, 2, 0, 0, 2, 0, 0, 2, 0});
  AtomMatrix diffPrev = make3({-3, 0, 0, -3, 0, 0, -3, 0, 0});

  eonc::neb::SimpleTangent strat;
  // Varying energies should not affect the result
  AtomMatrix t1 = strat.compute(diffNext, diffPrev, 1.0, 0.5, 2.0);
  AtomMatrix t2 = strat.compute(diffNext, diffPrev, 5.0, 10.0, -3.0);

  REQUIRE_THAT(t1, eonc::helpers::test::IsApprox(t2, 1e-12));
  AtomMatrix expected = (diffNext + diffPrev).normalized();
  REQUIRE_THAT(t1, eonc::helpers::test::IsApprox(expected, 1e-12));
}

// ===== ImprovedTangent =====================================================

TEST_CASE("ImprovedTangent: monotonically increasing energy uses next",
          "[neb]") {
  AtomMatrix diffNext = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix diffPrev = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  eonc::neb::ImprovedTangent strat;
  // energyNext > energy > energyPrev => use diffNext
  AtomMatrix tang = strat.compute(diffNext, diffPrev, 1.0, 0.0, 2.0);
  REQUIRE(tang.norm() == Catch::Approx(1.0).epsilon(1e-12));

  // tang should be parallel to diffNext (which is along x for atom 0)
  AtomMatrix diffNextNorm = diffNext / diffNext.norm();
  REQUIRE_THAT(tang, eonc::helpers::test::IsApprox(diffNextNorm, 1e-10));
}

TEST_CASE("ImprovedTangent: monotonically decreasing energy uses prev",
          "[neb]") {
  AtomMatrix diffNext = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix diffPrev = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  eonc::neb::ImprovedTangent strat;
  // energy > energyNext AND energyPrev > energy => use diffPrev
  AtomMatrix tang = strat.compute(diffNext, diffPrev, 1.0, 2.0, 0.0);
  REQUIRE(tang.norm() == Catch::Approx(1.0).epsilon(1e-12));

  AtomMatrix diffPrevNorm = diffPrev / diffPrev.norm();
  REQUIRE_THAT(tang, eonc::helpers::test::IsApprox(diffPrevNorm, 1e-10));
}

TEST_CASE("ImprovedTangent: extremum uses energy-weighted combination",
          "[neb]") {
  // At a minimum: energyPrev > energy < energyNext
  AtomMatrix diffNext = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix diffPrev = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  eonc::neb::ImprovedTangent strat;
  // energy = 0, energyPrev = 3, energyNext = 1
  // energyDiffPrev = 3-0 = 3, energyDiffNext = 1-0 = 1
  // min = 1, max = 3
  // energyDiffPrev(3) > energyDiffNext(1) => tang = diffNext*min + diffPrev*max
  //   = diffNext*1 + diffPrev*3
  AtomMatrix tang = strat.compute(diffNext, diffPrev, 0.0, 3.0, 1.0);
  REQUIRE(tang.norm() == Catch::Approx(1.0).epsilon(1e-12));

  // Expected unnormalized: diffNext*1 + diffPrev*3
  AtomMatrix expected = diffNext * 1.0 + diffPrev * 3.0;
  expected /= expected.norm();
  REQUIRE_THAT(tang, eonc::helpers::test::IsApprox(expected, 1e-10));
}

TEST_CASE("ImprovedTangent: maximum uses energy-weighted combination",
          "[neb]") {
  // At a maximum: energyPrev < energy > energyNext
  AtomMatrix diffNext = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix diffPrev = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  eonc::neb::ImprovedTangent strat;
  // energy = 5, energyPrev = 2, energyNext = 1
  // energyDiffPrev = 2-5 = -3, energyDiffNext = 1-5 = -4
  // |energyDiffPrev| = 3, |energyDiffNext| = 4
  // min = 3, max = 4
  // energyDiffPrev(-3) > energyDiffNext(-4) => tang = diffNext*min +
  // diffPrev*max
  //   = diffNext*3 + diffPrev*4
  AtomMatrix tang = strat.compute(diffNext, diffPrev, 5.0, 2.0, 1.0);
  REQUIRE(tang.norm() == Catch::Approx(1.0).epsilon(1e-12));

  AtomMatrix expected = diffNext * 3.0 + diffPrev * 4.0;
  expected /= expected.norm();
  REQUIRE_THAT(tang, eonc::helpers::test::IsApprox(expected, 1e-10));
}

// ===== forcePerp ===========================================================

TEST_CASE("forcePerp: removes parallel component", "[neb]") {
  // tangent along x for atom 0
  AtomMatrix tangent = AtomMatrix::Zero(3, 3);
  tangent(0, 0) = 1.0;
  // normalize
  tangent /= tangent.norm();

  // force has both parallel and perpendicular components
  AtomMatrix force = make3({3, 4, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix fp = eonc::neb::forcePerp(force, tangent);

  // Perpendicular force should have zero dot product with tangent
  REQUIRE(matDot(fp, tangent) == Catch::Approx(0.0).margin(1e-12));

  // The perpendicular part should be (0,4,0, 0,0,0, 0,0,0)
  REQUIRE(fp(0, 0) == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(fp(0, 1) == Catch::Approx(4.0));
}

TEST_CASE("forcePerp: purely parallel force yields zero", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  AtomMatrix force = make3({5, 0, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix fp = eonc::neb::forcePerp(force, tangent);
  REQUIRE(fp.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("forcePerp: purely perpendicular force is unchanged", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  AtomMatrix force = make3({0, 7, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix fp = eonc::neb::forcePerp(force, tangent);
  REQUIRE_THAT(fp, eonc::helpers::test::IsApprox(force, 1e-12));
}

// ===== climbingImageForce ==================================================

TEST_CASE("climbingImageForce: reverses parallel component", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  // force = (3, 4, 0, ...) => parallel = 3, perp = (0,4,0,...)
  AtomMatrix force = make3({3, 4, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix forceDNEB = AtomMatrix::Zero(3, 3);

  AtomMatrix fCI = eonc::neb::climbingImageForce(force, tangent, forceDNEB);

  // F_CI = F - 2*(F.t)*t = (3,4,0,...) - 2*3*(1,0,0,...) = (-3,4,0,...)
  REQUIRE(fCI(0, 0) == Catch::Approx(-3.0));
  REQUIRE(fCI(0, 1) == Catch::Approx(4.0));
}

TEST_CASE("OCINEB walkHelped scores the walked image", "[neb][ocineb]") {
  using eonc::neb::OCINEBController;
  // Parent DA first MMF: dimer raw force 0.043 on image 6, band CI
  // hopped to a neighbor at 3.84. Help is the 0.043.
  REQUIRE(OCINEBController::walkHelped(0.043, 2.3855, 0));
  REQUIRE_FALSE(OCINEBController::walkHelped(3.8373, 2.3855, 0));
  // Bicyclobutane: alignment reject, walked force rose.
  REQUIRE_FALSE(OCINEBController::walkHelped(3.5028, 1.4958, -1));
  // Alignment reject, walked force fell (status -1). The linear
  // penalty runs; this is not a successful walk.
  REQUIRE_FALSE(OCINEBController::walkHelped(1.1455, 12.5317, -1));
  // Positive curvature never counts as help.
  REQUIRE_FALSE(OCINEBController::walkHelped(0.01, 2.0, -2));
  REQUIRE_FALSE(OCINEBController::walkHelped(2.3855, 2.3855, 0));
}

TEST_CASE("OCINEB compares force improvement in the configured metric",
          "[neb][ocineb]") {
  using eonc::neb::OCINEBController;
  AtomMatrix forces(2, 3);
  forces << 0.03, 0.04, 0.0, 0.04, 0.0, 0.0;
  REQUIRE(OCINEBController::forceMeasure(forces, "max_atom") ==
          Catch::Approx(0.05));
  REQUIRE(OCINEBController::forceMeasure(forces, "norm") ==
          Catch::Approx(std::sqrt(0.0041)));
  REQUIRE(OCINEBController::forceMeasure(forces, "max_component") ==
          Catch::Approx(0.04));
  REQUIRE(OCINEBController::walkHelped(
      OCINEBController::forceMeasure(forces, "max_atom"), 0.06, 0));
  REQUIRE_FALSE(OCINEBController::walkHelped(
      OCINEBController::forceMeasure(forces, "norm"), 0.06, 0));
  REQUIRE_THROWS_AS(OCINEBController::forceMeasure(forces, "invalid"),
                    std::invalid_argument);
}

TEST_CASE("OCINEB handoff compares physical forces before the CI reflection",
          "[neb][ocineb]") {
  using eonc::neb::OCINEBController;
  AtomMatrix before = AtomMatrix::Zero(2, 3);
  before(0, 0) = 0.06;
  AtomMatrix tangent = AtomMatrix::Zero(2, 3);
  const double angle = std::acos(-1.0) / 8.0;
  tangent(0, 0) = std::cos(angle);
  tangent(1, 0) = std::sin(angle);
  const AtomMatrix projected =
      eonc::neb::climbingImageForce(before, tangent, AtomMatrix::Zero(2, 3));
  REQUIRE(projected.norm() == Catch::Approx(before.norm()));
  REQUIRE(OCINEBController::forceMeasure(projected, "max_atom") ==
          Catch::Approx(0.06 / std::sqrt(2.0)));
  REQUIRE(OCINEBController::walkHelped(
      0.05, OCINEBController::forceMeasure(before, "max_atom"), 0));
  REQUIRE_FALSE(OCINEBController::walkHelped(
      0.05, OCINEBController::forceMeasure(projected, "max_atom"), 0));
}

TEST_CASE("OCINEB positive curvature is not a converged climb",
          "[neb][ocineb]") {
  using eonc::neb::OCINEBController;
  REQUIRE(OCINEBController::convergedClimb(0.001, 0.01, 0));
  REQUIRE(OCINEBController::convergedClimb(0.001, 0.01, 1));
  REQUIRE(OCINEBController::convergedClimb(0.001, 0.01, -1));
  REQUIRE_FALSE(OCINEBController::convergedClimb(0.001, 0.01, -2));
  REQUIRE_FALSE(OCINEBController::convergedClimb(0.01, 0.01, 0));
  REQUIRE_FALSE(OCINEBController::convergedClimb(0.01, 0.01, -2));
}

TEST_CASE("climbingImageForce: includes DNEB contribution", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  AtomMatrix force = make3({3, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix forceDNEB = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix fCI = eonc::neb::climbingImageForce(force, tangent, forceDNEB);

  // F_CI = (3,0,...) - 2*3*(1,0,...) + (0,1,...) = (-3, 1, 0, ...)
  REQUIRE(fCI(0, 0) == Catch::Approx(-3.0));
  REQUIRE(fCI(0, 1) == Catch::Approx(1.0));
}

// ===== computeDNEB =========================================================

TEST_CASE("computeDNEB: zero when perpendicular force is zero", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  AtomMatrix fSpring = make3({0, 2, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix fPerp = AtomMatrix::Zero(3, 3);

  AtomMatrix dneb = eonc::neb::computeDNEB(fSpring, tangent, fPerp);
  REQUIRE(dneb.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("computeDNEB: zero when spring force is purely parallel", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  // Spring force purely along tangent => spring perp = 0 => DNEB = 0
  AtomMatrix fSpring = make3({5, 0, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix fPerp = make3({0, 3, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix dneb = eonc::neb::computeDNEB(fSpring, tangent, fPerp);
  REQUIRE(dneb.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("computeDNEB: switching function behavior", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  // Spring force has perpendicular component along z
  AtomMatrix fSpring = make3({0, 0, 2, 0, 0, 0, 0, 0, 0});
  // Perpendicular force along y
  AtomMatrix fPerp = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix dneb = eonc::neb::computeDNEB(fSpring, tangent, fPerp);

  // Spring perp = fSpring - (fSpring.tangent)*tangent = (0,0,2,...) (no
  // parallel component). fPerp normalized = (0,1,0,...)/1. Spring perp
  // projected out of fPerpDir: (0,0,2) - dot((0,0,2),(0,1,0))*(0,1,0) =
  // (0,0,2). switching = (2/pi)*atan(|fPerp|^2/|springPerp|^2) =
  // (2/pi)*atan(1/4)
  double expectedSwitch = 2.0 / eonc::helpers::pi * std::atan(1.0 / 4.0);
  // DNEB = (0,0,2,...) * switching
  REQUIRE(dneb(0, 2) == Catch::Approx(2.0 * expectedSwitch).epsilon(1e-10));
  // Other components should be zero (no y or x contribution)
  REQUIRE(dneb(0, 0) == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(dneb(0, 1) == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("computeDNEB: without switching keeps the perpendicular remainder",
          "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  AtomMatrix fSpring = make3({0, 0, 2, 0, 0, 0, 0, 0, 0});
  AtomMatrix fPerp = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});

  AtomMatrix dneb = eonc::neb::computeDNEB(fSpring, tangent, fPerp, false);

  REQUIRE(dneb(0, 2) == Catch::Approx(2.0).epsilon(1e-10));
  REQUIRE(dneb(0, 0) == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(dneb(0, 1) == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("DNEB_Projection honors doubly_nudged_switching", "[neb]") {
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();
  AtomMatrix force = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});
  AtomMatrix fSpring = make3({0, 0, 2, 0, 0, 0, 0, 0, 0});
  eonc::neb::SpringResult spring{AtomMatrix::Zero(3, 3), fSpring};
  eonc::neb::ImageForceData data{force, tangent, spring, 3, 3};

  AtomMatrix off = eonc::neb::DNEB_Projection{false}.project(data);
  AtomMatrix on = eonc::neb::DNEB_Projection{true}.project(data);

  double expectedSwitch = 2.0 / eonc::helpers::pi * std::atan(1.0 / 4.0);
  REQUIRE(off(0, 1) == Catch::Approx(1.0).epsilon(1e-10));
  REQUIRE(off(0, 2) == Catch::Approx(2.0).epsilon(1e-10));
  REQUIRE(on(0, 1) == Catch::Approx(1.0).epsilon(1e-10));
  REQUIRE(on(0, 2) == Catch::Approx(2.0 * expectedSwitch).epsilon(1e-10));
}

TEST_CASE("buildProjectionStrategy stores doubly_nudged_switching", "[neb]") {
  Parameters params;
  ParametersLoadAccess::neb_options(params).spring.doubly_nudged = true;
  ParametersLoadAccess::neb_options(params).spring.use_switching = false;
  auto strat = eonc::neb::buildProjectionStrategy(params);
  const auto *off = std::get_if<eonc::neb::DNEB_Projection>(&strat);
  REQUIRE(off != nullptr);
  REQUIRE_FALSE(off->use_switching);

  ParametersLoadAccess::neb_options(params).spring.use_switching = true;
  strat = eonc::neb::buildProjectionStrategy(params);
  const auto *on = std::get_if<eonc::neb::DNEB_Projection>(&strat);
  REQUIRE(on != nullptr);
  REQUIRE(on->use_switching);
}

// ===== constrainForce ======================================================

TEST_CASE("constrainForce: a free image loses its mean force", "[neb]") {
  AtomMatrix force = make3({3, 6, 9, 1, 2, 3, 2, 4, 6});

  eonc::neb::constrainForce(force, AtomMatrix::Ones(3, 3));

  // The column means are 2, 4 and 6.
  REQUIRE(force == make3({1, 2, 3, -1, -2, -3, 0, 0, 0}));
}

TEST_CASE("constrainForce: a fixed atom takes no force and keeps the mean",
          "[neb]") {
  AtomMatrix force = make3({3, 6, 9, 1, 2, 3, 2, 4, 6});

  eonc::neb::constrainForce(force, make3({1, 1, 1, 0, 0, 0, 1, 1, 1}));

  REQUIRE(force == make3({3, 6, 9, 0, 0, 0, 2, 4, 6}));
}

TEST_CASE("constrainForce: an atom fixed on one axis anchors that axis only",
          "[neb]") {
  AtomMatrix force = make3({3, 6, 9, 1, 2, 3, 2, 4, 6});

  eonc::neb::constrainForce(force, make3({1, 1, 0, 1, 1, 1, 1, 1, 1}));

  // x and y lose their mean; z keeps it, less the fixed entry.
  REQUIRE(force == make3({1, 2, 0, -1, -2, 3, 0, 0, 6}));
}

// ===== UniformSpring (computeSpringForce) ==================================

namespace {
std::shared_ptr<Matter> makeUniformSpringMatter() {
  Parameters params;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->resize(3);
  Matrix3d cell = Matrix3d::Identity() * 20.0;
  matter->setCell(cell);
  matter->setPeriodic(true);
  AtomMatrix pos = AtomMatrix::Zero(3, 3);
  pos(0, 0) = 1.0;
  pos(1, 0) = 3.0;
  pos(2, 0) = 5.0;
  matter->setPositions(pos);
  return matter;
}
} // namespace

TEST_CASE("UniformSpring: equal spacing gives zero parallel spring force",
          "[neb]") {
  const double ksp = 5.0;
  eonc::neb::UniformSpring spring{ksp};
  auto image = makeUniformSpringMatter();

  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  const AtomMatrix posDiffNext = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  const AtomMatrix posDiffPrev = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  const double distNext = posDiffNext.norm();
  const double distPrev = posDiffPrev.norm();

  auto result = spring.compute(1, tangent, distNext, distPrev, posDiffNext,
                               posDiffPrev, image);
  REQUIRE(result.forceSpringPar.norm() == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(result.forceSpring.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("UniformSpring: unequal spacing gives nonzero parallel spring force",
          "[neb]") {
  const double ksp = 5.0;
  eonc::neb::UniformSpring spring{ksp};
  auto image = makeUniformSpringMatter();

  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  const AtomMatrix posDiffNext = make3({2, 0, 0, 0, 0, 0, 0, 0, 0});
  const AtomMatrix posDiffPrev = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  const double distNext = posDiffNext.norm();
  const double distPrev = posDiffPrev.norm();

  auto result = spring.compute(1, tangent, distNext, distPrev, posDiffNext,
                               posDiffPrev, image);
  AtomMatrix expected = ksp * 1.0 * tangent;
  REQUIRE_THAT(result.forceSpringPar,
               eonc::helpers::test::IsApprox(expected, 1e-12));
  REQUIRE_THAT(result.forceSpring,
               eonc::helpers::test::IsApprox(expected, 1e-12));
}

// ===== WeightedSpring ======================================================

TEST_CASE("WeightedSpring: energy-weighted spring force", "[neb]") {
  // Image index 1, so we use springConstants[1] and springConstants[0]
  std::vector<double> kvals = {2.0, 4.0, 6.0};
  eonc::neb::WeightedSpring spring{kvals};

  AtomMatrix tangent = make3({0, 1, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();

  double distNext = 3.0;
  double distPrev = 2.0;

  // forceSpringPar = (kspNext*distNext - kspPrev*distPrev) * tangent
  //                = (4.0*3.0 - 2.0*2.0) * tangent = (12 - 4) * tangent =
  //                8*tangent
  auto result = spring.compute(1, tangent, distNext, distPrev);

  AtomMatrix expected = 8.0 * tangent;
  REQUIRE_THAT(result.forceSpringPar,
               eonc::helpers::test::IsApprox(expected, 1e-12));

  // Full spring force should be zero for weighted springs
  REQUIRE(result.forceSpring.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("OnsagerMachlupSpring: uses L(i-1) - L(i) per Mandelli eq. 13",
          "[neb][OnsagerMachlupSpring]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto image = std::make_shared<Matter>(pot, params);
  image->resize(3);
  Matrix3d cell = Matrix3d::Identity() * 20.0;
  image->setCell(cell);

  // Equal spacing so posNext + posPrev - 2*pos == 0; force comes purely from
  // base_k * (L_vecs[i - 1] - L_vecs[i]).
  AtomMatrix posPrev = make3({0, 0, 0, 0, 1, 0, 0, 0, 1});
  AtomMatrix pos = make3({1, 0, 0, 0, 1, 0, 0, 0, 1});
  AtomMatrix posNext = make3({2, 0, 0, 0, 1, 0, 0, 0, 1});
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});

  std::vector<AtomMatrix> L_vecs(3);
  L_vecs[0] = make3({3, 0, 0, 0, 0, 0, 0, 0, 0});  // L(i-1)
  L_vecs[1] = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});  // L(i)
  L_vecs[2] = make3({-5, 0, 0, 0, 0, 0, 0, 0, 0}); // L(i+1), must NOT be used

  eonc::neb::OnsagerMachlupSpring om{2.0, L_vecs};
  auto res = om.compute(1, tangent, posNext, posPrev, pos, image);

  // Expected: 2.0 * (L[0] - L[1]) projected onto x-tangent = 4.0 * tangent
  AtomMatrix expected = 4.0 * tangent;
  REQUIRE_THAT(res.forceSpringPar,
               eonc::helpers::test::IsApprox(expected, 1e-12));
}

// ===== GeometricSpring =====================================================

TEST_CASE("GeometricSpring: equal spacing gives zero parallel force",
          "[neb][GeometricSpring]") {
  eonc::neb::GeometricSpring spring{5.0};
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();
  auto result = spring.compute(1, tangent, 1.0, 1.0);
  REQUIRE(result.forceSpringPar.norm() == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(result.forceSpring.norm() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("GeometricSpring: force is k times the squared-distance difference",
          "[neb][GeometricSpring]") {
  eonc::neb::GeometricSpring spring{5.0};
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();
  const double distNext = 2.0;
  const double distPrev = 1.0;
  auto result = spring.compute(1, tangent, distNext, distPrev);
  AtomMatrix expected =
      5.0 * (distNext * distNext - distPrev * distPrev) * tangent;
  REQUIRE_THAT(result.forceSpringPar,
               eonc::helpers::test::IsApprox(expected, 1e-12));
}

TEST_CASE("GeometricSpring: a perpendicular step adds no parallel force",
          "[neb][GeometricSpring]") {
  eonc::neb::GeometricSpring spring{5.0};
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();
  const double s = 0.05;
  const double x = 0.0;
  for (double p : {0.001, 0.05, 0.1, 0.5}) {
    const double distNext = std::hypot(s - x, p);
    const double distPrev = std::hypot(s + x, p);
    auto result = spring.compute(1, tangent, distNext, distPrev);
    REQUIRE(result.forceSpringPar.norm() == Catch::Approx(0.0).margin(1e-12));
  }
}

TEST_CASE("GeometricSpring: parallel stiffness is 4 k s",
          "[neb][GeometricSpring]") {
  eonc::neb::GeometricSpring spring{5.0};
  AtomMatrix tangent = make3({1, 0, 0, 0, 0, 0, 0, 0, 0});
  tangent /= tangent.norm();
  const double s = 0.05;
  const double x = 0.01;
  const double distNext = s - x;
  const double distPrev = s + x;
  auto result = spring.compute(1, tangent, distNext, distPrev);
  AtomMatrix expected = -4.0 * 5.0 * s * x * tangent;
  REQUIRE_THAT(result.forceSpringPar,
               eonc::helpers::test::IsApprox(expected, 1e-12));
}

// ===== findSplineExtrema ===================================================

// Minimal mock Matter that provides getPotentialEnergy, getPositions,
// getForces, distanceTo, and pbc -- enough for findSplineExtrema.
#include "eon/Matter.h"

namespace {

/// Lightweight wrapper around Matter for spline extrema tests.
/// We cannot easily construct a full Matter without a .con file and potential,
/// so instead we test findSplineExtrema through the cubic-spline math
/// directly. We verify the cubic spline coefficient logic
/// with a hand-computed example.

/// Test the cubic spline extrema math directly using the polynomial
/// coefficients that findSplineExtrema would compute.
/// For a single interval with energy profile E(x) = a + b*x + c*x^2 + d*x^3,
/// extrema occur where dE/dx = b + 2*c*x + 3*d*x^2 = 0.
struct CubicInterval {
  double a, b, c, d;

  double energy(double f) const { return ((d * f + c) * f + b) * f + a; }
  double deriv(double f) const { return (3 * d * f + 2 * c) * f + b; }
  double curvature(double f) const { return 6 * d * f + 2 * c; }
};

} // namespace

TEST_CASE("findExtrema: parabolic barrier has one extremum in [0,1]", "[neb]") {
  // Construct a cubic polynomial that mimics a barrier between two images.
  // U1 = 0.0 at f=0, U2 = 0.0 at f=1, F1 = -1.0 (force along tangent),
  // F2 = 1.0 (force along tangent).
  //
  // findSplineExtrema uses these formulae for cubic coefficients:
  //   a = U1
  //   b = -F1
  //   c = 3*(U2-U1) + 2*F1 + F2
  //   d = -2*(U2-U1) - (F1+F2)
  double U1 = 0.0, U2 = 0.0;
  double F1 = -1.0, F2 = 1.0; // force projected onto tangent * dist

  CubicInterval seg;
  seg.a = U1;
  seg.b = -F1;                             // 1.0
  seg.c = 3.0 * (U2 - U1) + 2.0 * F1 + F2; // -1.0
  seg.d = -2.0 * (U2 - U1) - (F1 + F2);    // 0.0

  // d=0, so this is a quadratic: b + 2*c*f = 0 => f = -b/(2c) = 1/2
  REQUIRE(seg.d == Catch::Approx(0.0).margin(1e-15));
  double f_ext = -seg.b / (2.0 * seg.c);
  REQUIRE(f_ext == Catch::Approx(0.5));
  REQUIRE(f_ext >= 0.0);
  REQUIRE(f_ext <= 1.0);

  // Energy at the extremum
  double E_ext = seg.energy(f_ext);
  REQUIRE(E_ext == Catch::Approx(0.25));

  // Curvature should be negative (it's a maximum)
  double curv = seg.curvature(f_ext);
  REQUIRE(curv < 0.0);
  REQUIRE(curv == Catch::Approx(-2.0));
}

TEST_CASE("findExtrema: asymmetric cubic has two roots, may have extrema in "
          "[0,1]",
          "[neb]") {
  // U1=0, U2=0.5, F1=-2.0, F2=0.5
  double U1 = 0.0, U2 = 0.5;
  double F1 = -2.0, F2 = 0.5;

  CubicInterval seg;
  seg.a = U1;
  seg.b = -F1;                             // 2.0
  seg.c = 3.0 * (U2 - U1) + 2.0 * F1 + F2; // 1.5 - 4.0 + 0.5 = -2.0
  seg.d = -2.0 * (U2 - U1) - (F1 + F2);    // -1.0 + 1.5 = 0.5

  // dE/df = 3*d*f^2 + 2*c*f + b = 1.5*f^2 - 4*f + 2
  // Discriminant = (2c)^2 - 4*(3d)*b = 16 - 12 = 4
  double disc = seg.c * seg.c - 3.0 * seg.b * seg.d;
  REQUIRE(disc > 0.0);

  // Two roots from the cubic formula used in findSplineExtrema:
  // f1 = -(c + sqrt(disc)) / (3*d)
  // f2 = -(c - sqrt(disc)) / (3*d)
  double f1 = -(seg.c + std::sqrt(disc)) / (3.0 * seg.d);
  double f2 = -(seg.c - std::sqrt(disc)) / (3.0 * seg.d);

  // At least one should be in [0,1]
  bool has_extremum = (f1 >= 0 && f1 <= 1) || (f2 >= 0 && f2 <= 1);
  REQUIRE(has_extremum);

  // Verify that dE/df ~ 0 at the extrema
  if (f1 >= 0 && f1 <= 1) {
    REQUIRE(seg.deriv(f1) == Catch::Approx(0.0).margin(1e-10));
  }
  if (f2 >= 0 && f2 <= 1) {
    REQUIRE(seg.deriv(f2) == Catch::Approx(0.0).margin(1e-10));
  }
}

TEST_CASE("findExtrema: no extremum when derivative has no real root in [0,1]",
          "[neb]") {
  // Monotonically increasing cubic on [0,1]
  // U1=0, U2=10, F1=-20, F2=-20 (large forces pointing uphill)
  double U1 = 0.0, U2 = 10.0;
  double F1 = -20.0, F2 = -20.0;

  CubicInterval seg;
  seg.a = U1;
  seg.b = -F1;                             // 20
  seg.c = 3.0 * (U2 - U1) + 2.0 * F1 + F2; // 30 - 40 - 20 = -30
  seg.d = -2.0 * (U2 - U1) - (F1 + F2);    // -20 + 40 = 20

  // dE/df = 60*f^2 - 60*f + 20 = 20*(3f^2 - 3f + 1)
  // disc of quadratic: 9-12 = -3 < 0 => no real roots
  double disc = seg.c * seg.c - 3.0 * seg.b * seg.d;
  REQUIRE(disc < 0.0);
}

// One interval, images one angstrom apart along x, so the projected force
// times the spacing is the force itself. Energy and forces are stamped;
// the potential is not evaluated.
eonc::neb::ExtremaResult bandExtrema(double energy0, double force0,
                                     double energy1, double force1) {
  Parameters params;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto image = [&](double x, double energy, double forceX) {
    auto matter = std::make_shared<Matter>(pot, params);
    matter->resize(1);
    matter->setPeriodic(false);
    AtomMatrix pos(1, 3);
    pos.setZero();
    pos(0, 0) = x;
    matter->setPositions(pos);
    AtomMatrix force(1, 3);
    force.setZero();
    force(0, 0) = forceX;
    matter->setForces(force);
    matter->setComputedPotential(energy, 0.0);
    return matter;
  };
  std::vector<std::shared_ptr<Matter>> path{image(0.0, energy0, force0),
                                            image(1.0, energy1, force1)};
  std::vector<std::shared_ptr<AtomMatrix>> tangent;
  return eonc::neb::findSplineExtrema(path, tangent, 0);
}

TEST_CASE("findSplineExtrema: zero cubic term stores the barrier once",
          "[neb]") {
  // U1 = U2 = 0, F1 = -1, F2 = 1 => d = 0, one maximum at f = 0.5.
  auto result = bandExtrema(0.0, -1.0, 0.0, 1.0);
  REQUIRE(result.numExtrema == 1);
  REQUIRE(result.positions[0] == Catch::Approx(0.5).margin(1e-12));
  REQUIRE(result.energies[0] == Catch::Approx(0.25).margin(1e-12));
  REQUIRE(result.curvatures[0] == Catch::Approx(-2.0).margin(1e-12));
}

TEST_CASE("findSplineExtrema: repeated cubic root is stored once", "[neb]") {
  // d = 1, c = -1.5, b = 0.75 => discriminant 0, one root at f = 0.5.
  auto result = bandExtrema(0.0, -0.75, 0.25, -0.75);
  REQUIRE(result.numExtrema == 1);
  REQUIRE(result.positions[0] == Catch::Approx(0.5).margin(1e-12));
  REQUIRE(result.energies[0] == Catch::Approx(0.125).margin(1e-12));
  REQUIRE(result.curvatures[0] == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE("findSplineExtrema: two distinct roots in range are both kept",
          "[neb]") {
  // Roots at f = 0.25 and f = 0.75.
  auto result = bandExtrema(0.0, -0.5625, 0.0625, -0.5625);
  REQUIRE(result.numExtrema == 2);
  REQUIRE(result.positions[0] == Catch::Approx(0.25).margin(1e-12));
  REQUIRE(result.positions[1] == Catch::Approx(0.75).margin(1e-12));
  REQUIRE(result.energies[0] == Catch::Approx(0.0625).margin(1e-12));
  REQUIRE(result.energies[1] == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(result.curvatures[0] == Catch::Approx(-1.5).margin(1e-12));
  REQUIRE(result.curvatures[1] == Catch::Approx(1.5).margin(1e-12));
}

TEST_CASE("findSplineExtrema: no real stationary point stores nothing",
          "[neb]") {
  auto result = bandExtrema(0.0, -20.0, 10.0, -20.0);
  REQUIRE(result.numExtrema == 0);
}

TEST_CASE("constrainForce: one atom alone keeps its free force", "[neb]") {
  AtomMatrix f(1, 3);
  f << 1.5, -2.0, 0.75;
  eonc::neb::constrainForce(f, AtomMatrix::Ones(1, 3));
  REQUIRE(f(0, 0) == Catch::Approx(1.5));
  REQUIRE(f(0, 1) == Catch::Approx(-2.0));
  REQUIRE(f(0, 2) == Catch::Approx(0.75));

  AtomMatrix free(1, 3);
  free << 1.0, 1.0, 0.0;
  eonc::neb::constrainForce(f, free);
  REQUIRE(f(0, 0) == Catch::Approx(1.5));
  REQUIRE(f(0, 1) == Catch::Approx(-2.0));
  REQUIRE(f(0, 2) == 0.0);
}

} // namespace tests
