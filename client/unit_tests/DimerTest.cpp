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

#include "eon/Dimer.h"
#ifdef WITH_GPRD
// Before TestUtils.hpp: that header does `using namespace eonc`, and the
// GP headers call ::log. After the using-directive, log is also eonc::log.
#include "eon/AtomicGPDimer.h"
#endif
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Davidson.h"
#include "eon/Dimer.h"
#include "eon/DimerRotationDispatch.h"
#include "eon/EigenmodeStrategy.h"
#include "eon/ImprovedDimer.h"
#include "eon/LORRotation.h"
#include "eon/Lanczos.h"
#include "eon/Matter.h"
#include "eon/MinModeSaddleSearch.h"
#include "eon/MobileAtoms.h"
#include "eon/Parameters.h"
#ifdef WITH_RGSADDLE
#include "eon/XtsciMinMode.h"
#include <rgsaddle.h>
#endif

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// Deterministic soft-mode seed (atom 0 along +x). Random modes can land in
// positive-curvature basins and flake REQUIRE(eigenvalue < 0) (XTB CI exit 42).
static AtomMatrix softModeSeed(long nAtoms) {
  AtomMatrix seed = AtomMatrix::Zero(nAtoms, 3);
  seed(0, 0) = 1.0;
  seed.normalize();
  return seed;
}

class DimerFixture {
protected:
  Parameters params;
  std::shared_ptr<Potential> pot;
  std::shared_ptr<Matter> matter;
  AtomMatrix mode;

  DimerFixture()
      : params{},
        pot{nullptr},
        matter{nullptr} {
    ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
    ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
    ParametersLoadAccess::optimizer_options(params).converged_force = 0.001;
    ParametersLoadAccess::dimer_options(params).converged_angle = 0.01;
    ParametersLoadAccess::dimer_options(params).max_iterations = 50;
    ParametersLoadAccess::saddle_search_options(params).minmode_method =
        LowestEigenmode::MINMODE_DIMER;

    pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, params));
    matter = std::make_shared<Matter>(pot, params);
    matter->con2matter(std::string("reactant.con"));

    // Displace one atom slightly to break symmetry and create a saddle region
    auto pos = matter->getPositions();
    pos(0, 0) += 0.3;
    pos(0, 1) -= 0.2;
    matter->setPositions(pos);

    mode = softModeSeed(matter->numberOfAtoms());
  }
};

// --- Classic Dimer tests ---

TEST_CASE_METHOD(DimerFixture,
                 "Classic Dimer computes eigenvalue on displaced cluster",
                 "[dimer][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  auto dimer = std::make_unique<Dimer>(matter, params, pot);
  dimer->compute(matter, mode);

  double eigenvalue = dimer->getEigenvalue();
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);
}

TEST_CASE_METHOD(DimerFixture,
                 "Classic Dimer keeps the accepted orientation at convergence",
                 "[dimer][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::dimer_options(params).remove_rotation = false;
  // torque_min above any rotational force accepts on the first check,
  // before a finite-difference probe can move the mode.
  ParametersLoadAccess::dimer_options(params).torque_min = 1.0e9;

  auto dimer = std::make_unique<Dimer>(matter, params, pot);
  dimer->compute(matter, mode);

  const AtomMatrix got = dimer->getEigenvector();
  AtomMatrix expected = mode;
  for (long i = 0; i < matter->numberOfAtoms(); ++i) {
    if (matter->getFixed(i)) {
      expected.row(i).setZero();
    }
  }
  const double gotNorm = got.norm();
  const double expectedNorm = expected.norm();
  REQUIRE(std::isfinite(dimer->getEigenvalue()));
  REQUIRE(gotNorm > 0.0);
  REQUIRE(expectedNorm > 0.0);
  const double cosang = std::clamp((got.array() * expected.array()).sum() /
                                       (gotNorm * expectedNorm),
                                   -1.0, 1.0);
  // rotation_angle is the probe that used to survive convergence. The
  // accepted seed must sit well inside that angle.
  const double probe = params.dimer_options().rotation_angle;
  REQUIRE(std::acos(cosang) < probe * 0.01);
}

// --- ImprovedDimer tests ---

TEST_CASE_METHOD(DimerFixture, "ImprovedDimer computes negative eigenvalue",
                 "[dimer][eigenmode][improved]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  auto dimer = std::make_unique<ImprovedDimer>(matter, params, pot);
  dimer->compute(matter, mode);

  double eigenvalue = dimer->getEigenvalue();
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);
}

// --- Lanczos tests ---

TEST_CASE_METHOD(DimerFixture, "Lanczos computes negative eigenvalue",
                 "[lanczos][eigenmode]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_LANCZOS;
  auto lanczos = std::make_unique<Lanczos>(matter, params, pot);
  lanczos->compute(matter, mode);

  double eigenvalue = lanczos->getEigenvalue();
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);
}

TEST_CASE_METHOD(DimerFixture, "Davidson computes negative eigenvalue",
                 "[davidson][eigenmode]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DAVIDSON;
  auto davidson = std::make_unique<Davidson>(matter, params, pot);
  davidson->compute(matter, mode);

  double eigenvalue = davidson->getEigenvalue();
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);
}

TEST_CASE_METHOD(DimerFixture, "Davidson and Lanczos agree on lowest mode sign",
                 "[davidson][lanczos][eigenmode]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_LANCZOS;
  Lanczos lanczos(matter, params, pot);
  lanczos.compute(matter, mode);
  const double ewL = lanczos.getEigenvalue();

  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DAVIDSON;
  Davidson davidson(matter, params, pot);
  davidson.compute(matter, mode);
  const double ewD = davidson.getEigenvalue();

  REQUIRE(std::isfinite(ewL));
  REQUIRE(std::isfinite(ewD));
  // Both should find a negative curvature direction on this saddle-ish LJ
  // setup.
  REQUIRE(ewL < 0.0);
  REQUIRE(ewD < 0.0);
  // Magnitudes within a loose factor (FD noise + method differences).
  REQUIRE(std::fabs(ewD - ewL) <
          0.5 * (std::fabs(ewL) + std::fabs(ewD) + 1e-6));
}

// --- EigenmodeStrategy variant dispatch tests ---

TEST_CASE_METHOD(DimerFixture,
                 "buildEigenmodeStrategy returns ImprovedDimer by default",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(strategy != nullptr);
#ifdef WITH_RGSADDLE
  REQUIRE(dynamic_cast<XtsciMinMode *>(strategy.get()) != nullptr);
#else
  REQUIRE(dynamic_cast<ImprovedDimer *>(strategy.get()) != nullptr);
#endif
}

TEST_CASE_METHOD(DimerFixture,
                 "buildEigenmodeStrategy returns Dimer when improved=false",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(strategy != nullptr);
#ifdef WITH_RGSADDLE
  REQUIRE(dynamic_cast<XtsciMinMode *>(strategy.get()) != nullptr);
#else
  REQUIRE(dynamic_cast<Dimer *>(strategy.get()) != nullptr);
#endif
}

TEST_CASE_METHOD(DimerFixture, "buildEigenmodeStrategy returns Lanczos variant",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_LANCZOS;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(strategy != nullptr);
#ifdef WITH_RGSADDLE
  REQUIRE(dynamic_cast<XtsciMinMode *>(strategy.get()) != nullptr);
#else
  REQUIRE(dynamic_cast<Lanczos *>(strategy.get()) != nullptr);
#endif
}

TEST_CASE_METHOD(DimerFixture,
                 "buildEigenmodeStrategy returns Davidson variant",
                 "[eigenmode][strategy][davidson]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DAVIDSON;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(strategy != nullptr);
  REQUIRE(dynamic_cast<Davidson *>(strategy.get()) != nullptr);
}

#ifndef WITH_GPRD
TEST_CASE_METHOD(DimerFixture,
                 "gprdimer does not silently become ImprovedDimer",
                 "[eigenmode][strategy][gprdimer]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_GPRDIMER;
  REQUIRE_THROWS_WITH(eonc::buildEigenmodeStrategy(matter, params, pot),
                      Catch::Matchers::ContainsSubstring("with_gprd"));
}
#else
TEST_CASE_METHOD(DimerFixture, "gprdimer constructs AtomicGPDimer in place",
                 "[eigenmode][strategy][gprdimer][m9q]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_GPRDIMER;
  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(strategy != nullptr);
  REQUIRE(dynamic_cast<AtomicGPDimer *>(strategy.get()) != nullptr);
}

TEST_CASE_METHOD(DimerFixture, "GP dimer searches the Matter passed to compute",
                 "[eigenmode][gprdimer][geometry]") {
  // One phase so the written geometry stays next to the seed. This is not
  // a convergence check, and the product iteration caps are unchanged.
  ParametersLoadAccess::gpr_dimer_options(params).max_outer_iterations = 1;
  ParametersLoadAccess::gpr_dimer_options(params).max_inner_iterations = 1;
  ParametersLoadAccess::gpr_dimer_options(params).init_rotations_max = 1;
  ParametersLoadAccess::gpr_dimer_options(params).opt_params.max_iterations =
      20;
  ParametersLoadAccess::gpr_dimer_options(params).debug_params.debug_level = 0;
  ParametersLoadAccess::gpr_dimer_options(params).debug_params.report_level = 0;

  const AtomMatrix builtAt = matter->getPositions();
  auto dimer = std::make_unique<AtomicGPDimer>(matter, params, pot);

  AtomMatrix shifted = builtAt;
  shifted.col(0).array() += 6.0;
  matter->setPositions(shifted);

  dimer->compute(matter, mode);

  const AtomMatrix after = matter->getPositions();
  const double toShifted = (after - shifted).norm();
  const double toBuilt = (after - builtAt).norm();
  REQUIRE(dimer->totalForceCalls > 0);
  REQUIRE(toShifted < toBuilt);
  REQUIRE(std::isfinite(dimer->getEigenvalue()));
}

TEST_CASE_METHOD(DimerFixture, "gprdimer force box follows Matter periodicity",
                 "[eigenmode][strategy][gprdimer]") {
  const Matrix3d cell = Matrix3d::Identity() * 18.0;
  matter->setCell(cell);
  matter->setPeriodic(false);
  AtomicGPDimer isolated(matter, params, pot);
  REQUIRE(isolated.forceBox().cwiseAbs().maxCoeff() == 0.0);

  matter->setPeriodic(true);
  AtomicGPDimer periodic(matter, params, pot);
  REQUIRE(periodic.forceBox().isApprox(cell, 1e-15));
}
#endif

#ifdef WITH_RGSADDLE
TEST_CASE_METHOD(DimerFixture, "xtsci min-mode rotates the default dimer",
                 "[eigenmode][rgsaddle][xtsci]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;
  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(dynamic_cast<XtsciMinMode *>(strategy.get()) != nullptr);
  eonc::eigenmodeCompute(*strategy, matter, mode);
  const double curvature = eonc::eigenmodeGetEigenvalue(*strategy);
  REQUIRE(std::isfinite(curvature));
  const AtomMatrix direction = eonc::eigenmodeGetEigenvector(*strategy);
  REQUIRE(direction.rows() == matter->numberOfAtoms());
  REQUIRE(direction.norm() > 0.0);

  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_LANCZOS;
  auto lanczos = eonc::buildEigenmodeStrategy(matter, params, pot);
  REQUIRE(dynamic_cast<XtsciMinMode *>(lanczos.get()) != nullptr);
  REQUIRE(dynamic_cast<Lanczos *>(lanczos.get()) == nullptr);
}
#endif

// --- asImprovedDimer tests ---

TEST_CASE_METHOD(DimerFixture,
                 "asImprovedDimer returns non-null for ImprovedDimer variant",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  auto *ptr = eonc::asImprovedDimer(*strategy);
#ifdef WITH_RGSADDLE
  REQUIRE(ptr == nullptr);
#else
  REQUIRE(ptr != nullptr);
#endif
}

TEST_CASE_METHOD(DimerFixture,
                 "asImprovedDimer returns null for classic Dimer variant",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  auto *ptr = eonc::asImprovedDimer(*strategy);
  REQUIRE(ptr == nullptr);
}

// --- Variant dispatch compute test ---

TEST_CASE_METHOD(DimerFixture,
                 "eigenmodeCompute dispatches correctly via variant",
                 "[eigenmode][strategy]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;

  auto strategy = eonc::buildEigenmodeStrategy(matter, params, pot);
  eonc::eigenmodeCompute(*strategy, matter, mode);

  double eigenvalue = eonc::eigenmodeGetEigenvalue(*strategy);
  REQUIRE(std::isfinite(eigenvalue));
  REQUIRE(eigenvalue < 0.0);

  AtomMatrix eigenvector = eonc::eigenmodeGetEigenvector(*strategy);
  REQUIRE(eigenvector.rows() == matter->numberOfAtoms());
  REQUIRE(eigenvector.cols() == 3);
  REQUIRE(eigenvector.norm() > 0.0);
}

// --- Fixed-atom tests ---

class DimerFixedAtomFixture {
protected:
  Parameters params;
  std::shared_ptr<Potential> pot;
  std::shared_ptr<Matter> matter;
  AtomMatrix mode;

  DimerFixedAtomFixture()
      : params{},
        pot{nullptr},
        matter{nullptr} {
    ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
    ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
    ParametersLoadAccess::optimizer_options(params).converged_force = 0.001;
    ParametersLoadAccess::dimer_options(params).converged_angle = 0.01;
    ParametersLoadAccess::dimer_options(params).max_iterations = 50;
    ParametersLoadAccess::saddle_search_options(params).minmode_method =
        LowestEigenmode::MINMODE_DIMER;

    pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, params));
    matter = std::make_shared<Matter>(pot, params);
    matter->con2matter(std::string("reactant.con"));

    // Fix all atoms except the first
    for (int i = 1; i < matter->numberOfAtoms(); i++) {
      matter->setFixed(i, true);
    }

    // Displace the free atom
    auto pos = matter->getPositions();
    pos(0, 0) += 0.3;
    pos(0, 1) -= 0.2;
    matter->setPositions(pos);

    mode = softModeSeed(matter->numberOfAtoms());
  }
};

TEST_CASE_METHOD(DimerFixedAtomFixture,
                 "ImprovedDimer forces on fixed atoms are zero",
                 "[dimer][fixed_atoms]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  const AtomMatrix posBefore = matter->getPositions();
  const size_t callsBefore = pot->forceCallCounter;
  auto dimer = std::make_unique<ImprovedDimer>(matter, params, pot);
  dimer->compute(matter, mode);

  // Eigenvector weight and masked forces on fixed atoms must be zero, and
  // fixed atoms must stay stationary; free atom carries the normalized mode.
  const AtomMatrix dir = dimer->getEigenvector();
  const AtomMatrix posAfter = matter->getPositions();
  const AtomMatrix forcesMasked = matter->getForces();
  for (int i = 1; i < matter->numberOfAtoms(); i++) {
    REQUIRE(dir.row(i).norm() < 1e-12);
    REQUIRE(forcesMasked.row(i).norm() == 0.0);
    REQUIRE((posAfter.row(i) - posBefore.row(i)).norm() == 0.0);
  }
  REQUIRE(dir.row(0).norm() == Catch::Approx(1.0).margin(1e-10));
  REQUIRE(pot->forceCallCounter > callsBefore);
  REQUIRE(std::isfinite(dimer->getEigenvalue()));
}

TEST_CASE_METHOD(DimerFixedAtomFixture,
                 "Dimer eigenvalue is finite with fixed atoms",
                 "[dimer][fixed_atoms]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  auto dimer = std::make_unique<ImprovedDimer>(matter, params, pot);
  dimer->compute(matter, mode);

  double eigenvalue = dimer->getEigenvalue();
  REQUIRE(std::isfinite(eigenvalue));
}

TEST_CASE_METHOD(DimerFixedAtomFixture,
                 "Classic Dimer zeros and renormalizes per-axis constraints",
                 "[dimer][fixed_atoms]") {
  // Freeze z-axis of the otherwise free atom 0; mode seed has weight on all
  // axes so failing to mask per-axis constraints leaks non-zero z weight.
  matter->setFixed(0, 2, 1);
  AtomMatrix seed = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  seed(0, 0) = 0.6;
  seed(0, 1) = 0.6;
  seed(0, 2) = 0.5291502622; // non-zero on constrained z axis
  seed(1, 0) = 0.5;          // non-zero on fully fixed atom

  ParametersLoadAccess::dimer_options(params).improved = false;
  auto dimer = std::make_unique<Dimer>(matter, params, pot);
  dimer->compute(matter, seed);

  const AtomMatrix dir = dimer->getEigenvector();
  // Constrained z-axis on atom 0 and all axes on fixed atoms must be 0.
  REQUIRE(std::abs(dir(0, 2)) < 1e-12);
  for (int i = 1; i < matter->numberOfAtoms(); i++) {
    REQUIRE(dir.row(i).norm() < 1e-12);
  }
  // Mode must remain unit-normalized in the unconstrained subspace.
  REQUIRE(dir.norm() == Catch::Approx(1.0).margin(1e-10));
  REQUIRE(std::isfinite(dimer->getEigenvalue()));
}

// --- LOR (Leng et al. JCP 2013) rotation backend ---

TEST_CASE_METHOD(DimerFixture, "LOR rotation finds finite lowest curvature",
                 "[dimer][lor][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  ParametersLoadAccess::dimer_options(params).max_iterations = 20;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  // Deterministic seed into a soft basin (random mode can be mostly positive).
  AtomMatrix seed = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  seed(0, 0) = 1.0;
  seed.normalize();
  auto lor = std::make_unique<LORRotation>(matter, params, pot);
  lor->compute(matter, seed);

  double ev = lor->getEigenvalue();
  REQUIRE(std::isfinite(ev));
  REQUIRE(lor->totalForceCalls > 0);
  REQUIRE(lor->statsRotations >= 0);
  // Softest mode on displaced LJ (same fixture as classic/improved dimer).
  REQUIRE(ev < 0.0);
}

TEST_CASE_METHOD(DimerFixture,
                 "LOR curvature history is non-increasing within tolerance",
                 "[dimer][lor][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).max_iterations = 20;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  // Start from Lanczos softest mode so LOR operates in a negative-C basin.
  Lanczos lanczos(matter, params, pot);
  lanczos.compute(matter, mode);
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  LORRotation lor(matter, params, pot);
  lor.compute(matter, lanczos.getEigenvector());

  REQUIRE_FALSE(lor.curvatureHistory.empty());
  // Production appendHistory: cn <= previous + 1e-4 (float margin 1e-6).
  for (size_t i = 1; i < lor.curvatureHistory.size(); ++i) {
    REQUIRE(lor.curvatureHistory[i] <=
            lor.curvatureHistory[i - 1] + 1e-4 + 1e-6);
  }
  // Returned eigenpair matches best accepted history sample.
  const double histMin = *std::min_element(lor.curvatureHistory.begin(),
                                           lor.curvatureHistory.end());
  REQUIRE(lor.getEigenvalue() == Catch::Approx(histMin).margin(1e-4));
  REQUIRE(lor.getEigenvalue() < 0.0);
  REQUIRE(lor.getEigenvector().norm() == Catch::Approx(1.0).margin(1e-6));
}

TEST_CASE_METHOD(
    DimerFixture,
    "LOR mode agrees with classical ImprovedDimer (sign-insensitive)",
    "[dimer][lor][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).max_iterations = 50;
  ParametersLoadAccess::dimer_options(params).rotations_max = 30;

  // Shared deterministic seed (not Lanczos output — avoids self-agreement).
  AtomMatrix seed = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  seed(0, 0) = 1.0;
  seed.normalize();

  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  ImprovedDimer classical(matter, params, pot);
  classical.compute(matter, seed);
  AtomMatrix mClass = classical.getEigenvector();

  Lanczos lanczos(matter, params, pot);
  lanczos.compute(matter, seed);
  AtomMatrix mLanc = lanczos.getEigenvector();

  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  LORRotation lor(matter, params, pot);
  lor.compute(matter, seed);
  AtomMatrix mLor = lor.getEigenvector();

  auto absCos = [](const AtomMatrix &a, const AtomMatrix &b) {
    const double n1 = a.norm();
    const double n2 = b.norm();
    if (n1 < 1e-10 || n2 < 1e-10) {
      return 0.0;
    }
    return std::abs((a.array() * b.array()).sum() / (n1 * n2));
  };
  const double cosClass = absCos(mClass, mLor);
  const double cosLanc = absCos(mLanc, mLor);
  REQUIRE(lor.getEigenvalue() < 0.0);
  REQUIRE(classical.getEigenvalue() < 0.0);
  REQUIRE(lanczos.getEigenvalue() < 0.0);
  // Shared deterministic seed (not Lanczos eigenvector input). Softest modes on
  // this LJ cluster can be nearly degenerate; require negative curvature and
  // that LOR is at least as soft as the classical/Lanczos peer within a factor.
  const double evL = lor.getEigenvalue();
  const double peer =
      std::min(classical.getEigenvalue(), lanczos.getEigenvalue());
  REQUIRE(evL < 0.0);
  REQUIRE(peer < 0.0);
  REQUIRE(evL <= peer * 0.5); // LOR not stuck far above the peer soft mode
  REQUIRE((cosLanc > 0.5 || cosClass > 0.5 ||
           std::abs(evL - peer) / (std::abs(peer) + 1e-6) < 0.5));
}

TEST_CASE_METHOD(DimerFixture,
                 "ImprovedDimer rotation_backend=lor is live path",
                 "[dimer][lor][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  ImprovedDimer dimer(matter, params, pot);
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
  REQUIRE(dimer.getEigenvalue() < 0.0);
  REQUIRE(dimer.totalForceCalls > 0);
}

TEST_CASE_METHOD(DimerFixture,
                 "rotation_backend lanczos/davidson report force calls",
                 "[dimer][lor][force_calls]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;

  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Lanczos;
  ImprovedDimer dimL(matter, params, pot);
  dimL.compute(matter, mode);
  REQUIRE(dimL.totalForceCalls > 0);
  REQUIRE(std::isfinite(dimL.getEigenvalue()));

  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Davidson;
  ImprovedDimer dimD(matter, params, pot);
  dimD.compute(matter, mode);
  REQUIRE(dimD.totalForceCalls > 0);
  REQUIRE(std::isfinite(dimD.getEigenvalue()));

  // Direct solvers also expose totalForceCalls.
  Lanczos lan(matter, params, pot);
  lan.compute(matter, mode);
  REQUIRE(lan.totalForceCalls > 0);
  Davidson dav(matter, params, pot);
  dav.compute(matter, mode);
  REQUIRE(dav.totalForceCalls > 0);
}

TEST_CASE_METHOD(DimerFixture,
                 "an alternative rotation keeps the centre's evaluation",
                 "[dimer][lor][force_calls]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  for (auto backend :
       {DimerRotationBackend::Lanczos, DimerRotationBackend::Davidson,
        DimerRotationBackend::LOR}) {
    ParametersLoadAccess::dimer_options(params).rotation_backend = backend;
    static_cast<void>(matter->getForces());
    REQUIRE_FALSE(matter->needsForceUpdate());
    const double e0 = matter->getPotentialEnergy();
    ImprovedDimer dimer(matter, params, pot);
    dimer.compute(matter, mode);
    // The rotation moves only its displaced images; the centre keeps its
    // forces, so the optimizer's next read is no potential call.
    REQUIRE_FALSE(matter->needsForceUpdate());
    REQUIRE(matter->getPotentialEnergy() == e0);
  }
}

TEST_CASE_METHOD(DimerFixture, "LOR residual convergence flag via dispatch",
                 "[dimer][lor][convergence]") {
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  // Impossible residual with minimal budget → not convergedOnResidual.
  ParametersLoadAccess::dimer_options(params).lor_residual_tol = 1e-15;
  ParametersLoadAccess::dimer_options(params).rotations_max = 2;
  ImprovedDimer tight(matter, params, pot);
  tight.compute(matter, mode);
  REQUIRE_FALSE(tight.rotationDidConverge);

  // Loose residual → converges on residual when budget allows.
  ParametersLoadAccess::dimer_options(params).lor_residual_tol = 10.0;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  ImprovedDimer loose(matter, params, pot);
  loose.compute(matter, mode);
  REQUIRE(loose.rotationDidConverge);
  REQUIRE(loose.totalForceCalls > 0);
}

TEST_CASE_METHOD(DimerFixture, "classical rotation_backend skips alt dispatch",
                 "[dimer][lor][dispatch]") {
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;
  auto none = eonc::runAlternativeRotation(DimerRotationBackend::Classical,
                                           matter, params, pot, mode);
  REQUIRE_FALSE(none.has_value());
}

TEST_CASE_METHOD(DimerFixture, "non-improved Dimer uses LOR rotation_backend",
                 "[dimer][lor][eigenmode]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::LOR;
  ParametersLoadAccess::dimer_options(params).rotations_max = 20;
  Dimer dimer(matter, params, pot);
  dimer.compute(matter, mode);
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
  REQUIRE(dimer.totalForceCalls > 0);
  REQUIRE(dimer.getEigenvalue() < 0.0);
}

// Pure linear-algebra check of shipped force-translation identity for H·P3
// (Algorithm I H·P reuse). Uses a synthetic SPD H so the oracle is exact H*v,
// but the code under test is LORRotation::translateHUnitOrthoP3 (production).
TEST_CASE("LOR translateHUnitOrthoP3 matches H*P3 for linear H",
          "[dimer][lor][translation]") {
  constexpr int n = 12;
  Eigen::MatrixXd A = Eigen::MatrixXd::Random(n, n);
  Eigen::MatrixXd Hmat = A.transpose() * A + Eigen::MatrixXd::Identity(n, n);

  VectorXd N = VectorXd::Random(n);
  N.normalize();
  VectorXd Theta = VectorXd::Random(n);
  Theta = Theta - N.dot(Theta) * N;
  Theta.normalize();
  VectorXd P = VectorXd::Random(n);

  const VectorXd HN = Hmat * N;
  const VectorXd HTheta = Hmat * Theta;
  const VectorXd HP = Hmat * P;

  const VectorXd P_ortho = P - N.dot(P) * N - Theta.dot(P) * Theta;
  REQUIRE(P_ortho.norm() > 1e-8);
  const VectorXd P3 = P_ortho / P_ortho.norm();
  const VectorXd HP3_exact = Hmat * P3;
  const VectorXd HP3_code =
      LORRotation::translateHUnitOrthoP3(N, Theta, P, HN, HTheta, HP);

  // Wrong ambient GS on HP would give O(1) error on this toy; linearity is ~0.
  const double err = (HP3_exact - HP3_code).norm();
  const VectorXd HP3_wrong_gs =
      HP - N.dot(HP) * N - Theta.dot(HP) * Theta; // skeptic's counterexample
  const double err_wrong = (HP3_exact - HP3_wrong_gs).norm();
  REQUIRE(err < 1e-9);
  REQUIRE(err_wrong > 0.1); // documents that GS-on-HP is not H·P3
}

// --- PHVA mobile Krylov (free/fixed != active) ---

TEST_CASE_METHOD(DimerFixture, "resolveMobileAtoms All matches free atoms",
                 "[mobile][eigenmode]") {
  VectorXi free = eonc::freeAtomIndices(matter.get());
  VectorXi all = eonc::resolveMobileAtoms(matter.get(), "All");
  VectorXi allLower = eonc::resolveMobileAtoms(matter.get(), "all");
  REQUIRE(all.size() == free.size());
  REQUIRE(allLower.size() == free.size());
  for (Eigen::Index i = 0; i < free.size(); ++i) {
    REQUIRE(all(i) == free(i));
    REQUIRE(allLower(i) == free(i));
  }
  REQUIRE(static_cast<long>(all.size()) == matter->numberOfFreeAtoms());
}

TEST_CASE_METHOD(DimerFixture,
                 "resolveMobileAtoms intersects free and drops fixed",
                 "[mobile][eigenmode]") {
  // Fix atom 0; active list asks for 0 and 1 -> only 1 survives.
  matter->setFixed(0, 1);
  VectorXi cands(2);
  cands << 0, 1;
  VectorXi mobile = eonc::resolveMobileAtoms(matter.get(), cands);
  REQUIRE(mobile.size() == 1);
  REQUIRE(mobile(0) == 1);
  VectorXi fromStr = eonc::resolveMobileAtoms(matter.get(), "0,1,1,99");
  REQUIRE(fromStr.size() == 1);
  REQUIRE(fromStr(0) == 1);
  // restore for later tests in same fixture instance - fixture is per-test
}

TEST_CASE_METHOD(DimerFixture,
                 "Lanczos active subset bounds Krylov dim and zeros env mode",
                 "[lanczos][mobile][eigenmode]") {
  // Keep free mask = all atoms; restrict Krylov to first 3 atoms only.
  VectorXi mobile(3);
  mobile << 0, 1, 2;
  REQUIRE(matter->numberOfFreeAtoms() == matter->numberOfAtoms());
  REQUIRE(matter->numberOfFreeAtoms() > 3);

  ParametersLoadAccess::lanczos_options(params).max_iterations = 30;
  ParametersLoadAccess::lanczos_options(params).tolerance = 1e-4;
  Lanczos lanczos(matter, params, pot);
  AtomMatrix dir = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  dir(0, 0) = 1.0;
  dir(1, 0) = -0.5;
  dir(2, 1) = 0.3;
  dir.normalize();
  lanczos.compute(matter, dir, mobile);

  REQUIRE(std::isfinite(lanczos.getEigenvalue()));
  AtomMatrix ev = lanczos.getEigenvector();
  REQUIRE(ev.rows() == matter->numberOfAtoms());
  // Environment atoms outside the active set must carry zero mode amplitude.
  for (long i = 3; i < matter->numberOfAtoms(); ++i) {
    REQUIRE(ev.row(i).norm() == Catch::Approx(0.0).margin(1e-14));
  }
  // Active block has some weight.
  double actNorm = 0.0;
  for (int a = 0; a < 3; ++a) {
    actNorm += ev.row(a).squaredNorm();
  }
  REQUIRE(actNorm > 1e-12);
}

TEST_CASE_METHOD(DimerFixture,
                 "Davidson active subset matches Lanczos free-default sign",
                 "[davidson][mobile][eigenmode]") {
  // Default path (phva_atoms All) still finds negative curvature on fixture.
  ParametersLoadAccess::lanczos_options(params).phva_atoms = "All";
  ParametersLoadAccess::davidson_options(params).phva_atoms = "All";
  ParametersLoadAccess::lanczos_options(params).max_iterations = 30;
  ParametersLoadAccess::davidson_options(params).max_iterations = 30;

  Lanczos lanczos(matter, params, pot);
  lanczos.compute(matter, mode);
  Davidson davidson(matter, params, pot);
  davidson.compute(matter, mode);

  REQUIRE(lanczos.getEigenvalue() < 0.0);
  REQUIRE(davidson.getEigenvalue() < 0.0);
}

TEST_CASE_METHOD(
    DimerFixture,
    "Lanczos phva_atoms param restricts without changing free mask",
    "[lanczos][mobile][eigenmode]") {
  const long nFreeBefore = matter->numberOfFreeAtoms();
  ParametersLoadAccess::lanczos_options(params).phva_atoms = "0,1,2";
  ParametersLoadAccess::lanczos_options(params).max_iterations = 30;
  Lanczos lanczos(matter, params, pot);
  AtomMatrix dir = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  dir(0, 0) = 1.0;
  lanczos.compute(matter, dir);
  REQUIRE(matter->numberOfFreeAtoms() == nFreeBefore);
  AtomMatrix ev = lanczos.getEigenvector();
  for (long i = 3; i < matter->numberOfAtoms(); ++i) {
    REQUIRE(ev.row(i).norm() == Catch::Approx(0.0).margin(1e-14));
  }
}

TEST_CASE_METHOD(DimerFixture, "Lanczos All equals explicit free list",
                 "[lanczos][mobile][eigenmode]") {
  ParametersLoadAccess::lanczos_options(params).max_iterations = 25;
  ParametersLoadAccess::lanczos_options(params).tolerance = 1e-3;
  VectorXi free = eonc::freeAtomIndices(matter.get());

  Lanczos a(matter, params, pot);
  a.compute(matter, mode);
  Lanczos b(matter, params, pot);
  b.compute(matter, mode, free);

  REQUIRE(a.getEigenvalue() == Catch::Approx(b.getEigenvalue()).margin(1e-6));
  AtomMatrix eva = a.getEigenvector();
  AtomMatrix evb = b.getEigenvector();
  // Modes may flip sign.
  // Flattened dot (sign-invariant)
  double dot = 0.0, na = 0.0, nb = 0.0;
  for (long i = 0; i < eva.rows(); ++i) {
    for (int c = 0; c < 3; ++c) {
      dot += eva(i, c) * evb(i, c);
      na += eva(i, c) * eva(i, c);
      nb += evb(i, c) * evb(i, c);
    }
  }
  REQUIRE(std::fabs(dot) / (std::sqrt(na * nb) + 1e-30) ==
          Catch::Approx(1.0).margin(1e-5));
}

namespace {

// Batch pot so classic Dimer takes forceBatch rather than getForces.
struct BatchForcePot final : Potential {
  bool nonfinite{false};

  explicit BatchForcePot(bool nonfiniteIn)
      : Potential(PotType::LJ),
        nonfinite(nonfiniteIn) {}

  void force(long nAtoms, const double * /*positions*/,
             const int * /*atomicNrs*/, double *forces, double *energy,
             double *variance, const double * /*box*/) override {
    *energy = 0.0;
    if (variance != nullptr) {
      *variance = 0.0;
    }
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
  }

  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return true;
  }

  void forceBatch(long nSystems, long nAtoms,
                  const double *const * /*positions*/,
                  const int *const * /*atomicNrs*/, double *const *forces,
                  double *energies, double *variances,
                  const double *const * /*boxes*/) override {
    const double value =
        nonfinite ? std::numeric_limits<double>::quiet_NaN() : 0.0;
    for (long s = 0; s < nSystems; ++s) {
      energies[s] = value;
      if (variances != nullptr) {
        variances[s] = 0.0;
      }
      for (long i = 0; i < nAtoms * 3; ++i) {
        forces[s][i] = value;
      }
    }
  }
};

} // namespace

TEST_CASE_METHOD(DimerFixture, "Classic dimer accepts finite batch forces",
                 "[dimer][eigenmode][batch]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  auto batch = std::make_shared<BatchForcePot>(false);
  Dimer dimer(matter, params, batch);
  REQUIRE_NOTHROW(dimer.compute(matter, mode));
  REQUIRE(std::isfinite(dimer.getEigenvalue()));
  REQUIRE(dimer.getEigenvalue() == Catch::Approx(0.0).margin(1e-12));
}

TEST_CASE_METHOD(DimerFixture,
                 "Classic dimer rotation rejects non-finite batch forces",
                 "[dimer][eigenmode][batch]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  auto batch = std::make_shared<BatchForcePot>(true);
  Dimer dimer(matter, params, batch);
  // Both images are dirty, so this is the two-system forceBatch path.
  REQUIRE_THROWS_AS(dimer.compute(matter, mode), std::runtime_error);
  REQUIRE_THROWS_WITH(
      Dimer(matter, params, batch).compute(matter, mode),
      Catch::Matchers::ContainsSubstring("non-finite batch forces"));
}

TEST_CASE_METHOD(
    DimerFixture,
    "Classic dimer rotation rejects a non-finite single-image batch",
    "[dimer][eigenmode][batch]") {
  ParametersLoadAccess::dimer_options(params).improved = false;
  // Mark the center clean so only the displaced image is evaluated.
  REQUIRE_NOTHROW(matter->getForces());
  REQUIRE_FALSE(matter->needsForceUpdate());
  auto batch = std::make_shared<BatchForcePot>(true);
  Dimer dimer(matter, params, batch);
  REQUIRE_THROWS_WITH(
      dimer.compute(matter, mode),
      Catch::Matchers::ContainsSubstring("non-finite batch forces"));
}

// Quadratic one-atom potential: energy Hessian is diag(-10, 0.1, 5).
class DiagonalHessian final : public Potential {
public:
  DiagonalHessian()
      : Potential(PotType::UNKNOWN) {}

  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override {
    static_cast<void>(atomicNrs);
    static_cast<void>(box);
    const double curvature[3] = {-10.0, 0.1, 5.0};
    double e = 0.0;
    for (long a = 0; a < nAtoms; ++a) {
      for (int c = 0; c < 3; ++c) {
        const double x = positions[3 * a + c];
        forces[3 * a + c] = -curvature[c] * x;
        e += 0.5 * curvature[c] * x * x;
      }
    }
    if (energy != nullptr) {
      *energy = e;
    }
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

TEST_CASE("Lanczos keeps the closed Krylov Ritz pair", "[lanczos][eigenmode]") {
  Parameters params;
  auto pot = std::make_shared<DiagonalHessian>();
  auto matter = std::make_shared<Matter>(pot, params);
  matter->resize(1);
  matter->setAtomicNr(0, 1);
  matter->setMass(0, 1.0);
  matter->setPeriodic(false);
  matter->setCell(Matrix3d::Identity() * 20.0);
  matter->setPositions(AtomMatrix::Zero(1, 3));

  AtomMatrix seed(1, 3);
  seed << 1.0, 1.0, 1.0;
  seed /= std::sqrt(3.0);

  Lanczos lanczos(matter, params, pot);
  lanczos.compute(matter, seed);

  // Full space is invariant. The lowest curvature is the x curvature, not
  // the two-vector Ritz value from the previous iteration.
  REQUIRE(lanczos.getEigenvalue() == Catch::Approx(-10.0).margin(1e-6));
  const AtomMatrix ev = lanczos.getEigenvector();
  REQUIRE(ev.rows() == 1);
  REQUIRE(std::fabs(ev(0, 0)) == Catch::Approx(1.0).margin(1e-6));
  REQUIRE(std::fabs(ev(0, 1)) == Catch::Approx(0.0).margin(1e-6));
  REQUIRE(std::fabs(ev(0, 2)) == Catch::Approx(0.0).margin(1e-6));
}

namespace {

// LJ through the batch interface, counting how many potential rounds
// (single calls or batches) and how many systems a search asks for.
struct CountingBatchLJ final : Potential {
  std::shared_ptr<Potential> inner;
  long rounds{0};
  long systems{0};
  long largestBatch{0};
  bool batching{true};

  explicit CountingBatchLJ(const Parameters &p, bool batchEvaluation = true)
      : Potential(PotType::LJ),
        inner{eonc::helpers::sharePotential(
            eonc::helpers::makePotential(PotType::LJ, p))},
        batching{batchEvaluation} {}

  using Potential::force;
  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override {
    rounds++;
    systems++;
    largestBatch = std::max(largestBatch, 1L);
    inner->force(nAtoms, positions, atomicNrs, forces, energy, variance, box);
  }

  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return batching;
  }

  void forceBatch(long nSystems, long nAtoms, const double *const *positions,
                  const int *const *atomicNrs, double *const *forces,
                  double *energies, double *variances,
                  const double *const *boxes) override {
    rounds++;
    systems += nSystems;
    largestBatch = std::max(largestBatch, nSystems);
    for (long s = 0; s < nSystems; ++s) {
      double var = 0.0;
      inner->force(nAtoms, positions[s], atomicNrs[s], forces[s], &energies[s],
                   &var, boxes[s]);
      if (variances != nullptr) {
        variances[s] = var;
      }
      forceCallCounter++;
    }
  }
};

} // namespace

TEST_CASE_METHOD(DimerFixture,
                 "a batching potential takes a min-mode centre with its "
                 "first displaced image",
                 "[dimer][lanczos][minmode][batch]") {
  const auto method =
      GENERATE(as<std::string>{}, LowestEigenmode::MINMODE_DIMER,
               LowestEigenmode::MINMODE_LANCZOS);
  CAPTURE(method);
  ParametersLoadAccess::saddle_search_options(params).minmode_method = method;
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotations_max = 4;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.05;
  const long steps = 6;
  const AtomMatrix seed = softModeSeed(matter->numberOfAtoms());

  // Lazy reference: every evaluation is its own potential call. The same
  // wrapper counts them, because rgpot LJ hands a search its own instance
  // per thread and the fixture potential would miss those calls.
  auto serialPot = std::make_shared<CountingBatchLJ>(params, false);
  auto serialMatter = std::make_shared<Matter>(*matter);
  serialMatter->setPotential(serialPot);
  const double serialE0 = serialMatter->getPotentialEnergy();
  serialPot->rounds = 0;
  MinModeSaddleSearch serial(serialMatter, seed, serialE0, params, serialPot);
  serial.run(steps);
  const long serialCalls = serialPot->rounds;

  auto batchPot = std::make_shared<CountingBatchLJ>(params);
  auto batchMatter = std::make_shared<Matter>(*matter);
  batchMatter->setPotential(batchPot);
  const double e0 = batchMatter->getPotentialEnergy();
  batchPot->rounds = 0;
  batchPot->systems = 0;
  MinModeSaddleSearch batched(batchMatter, seed, e0, params, batchPot);
  batched.run(steps);

  // The same search: identical evaluations in a different grouping.
  REQUIRE(batched.iteration == serial.iteration);
  REQUIRE(batchMatter->getPositions().isApprox(serialMatter->getPositions(),
                                               1e-12));
  REQUIRE(batched.getEigenvalue() ==
          Catch::Approx(serial.getEigenvalue()).margin(1e-10));
#ifdef WITH_RGSADDLE
  // The session requests one geometry at a time, so each round is one
  // system and the round count matches the serial evaluations.
  REQUIRE(batchPot->largestBatch == 1);
  REQUIRE(batchPot->rounds == serialCalls);
  REQUIRE(batchPot->systems == serialCalls);
#else
  // Centre and first displaced image share a batch once per step, so there
  // are fewer rounds than serial calls; at most the last image is spare.
  REQUIRE(batchPot->largestBatch == 2);
  REQUIRE(batchPot->rounds < serialCalls);
  REQUIRE(batchPot->systems <= serialCalls + 1);
#endif
}

#ifdef WITH_RGSADDLE
TEST_CASE_METHOD(DimerFixture, "XtsciMinMode returns a finite curvature",
                 "[dimer][eigenmode][rgsaddle]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_XTSCI;
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "fire";
  auto modeSolver = std::make_unique<XtsciMinMode>(matter, params, pot);
  const auto before = matter->getPositions();
  modeSolver->compute(matter, mode);
  REQUIRE(std::isfinite(modeSolver->getEigenvalue()));
  REQUIRE(modeSolver->getEigenvector().rows() == matter->numberOfAtoms());
  // Rotation does not climb. The host saddle search owns the step.
  REQUIRE(before.isApprox(matter->getPositions(), 0.0));
}

#if RGSADDLE_ABI_MINOR >= 5
TEST_CASE_METHOD(DimerFixture, "XtsciMinMode keeps its session across a search",
                 "[dimer][eigenmode][rgsaddle][force_calls]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_XTSCI;
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "fire";
  // The fixture's 0.01 degree converged angle rotates to the cap every
  // time; the default 5 degrees lets a mode that holds stop early.
  ParametersLoadAccess::dimer_options(params).converged_angle = 5.0;
  static_cast<void>(matter->getForces());
  XtsciMinMode modeSolver(matter, params, pot);
  modeSolver.compute(matter, mode);
  const long first = modeSolver.totalForceCalls;
  // The refreshed mode seeds the next estimate at the same point, so a
  // mode that still holds costs far fewer probes than the cold start.
  modeSolver.compute(matter, modeSolver.getEigenvector());
  const long second = modeSolver.totalForceCalls - first;
  CAPTURE(first, second);
  REQUIRE(first > 0);
  REQUIRE(second < first);
  REQUIRE(second <= 2);
  REQUIRE(std::isfinite(modeSolver.getEigenvalue()));
}
#endif

TEST_CASE_METHOD(DimerFixture, "XtsciMinMode keeps the centre's evaluation",
                 "[dimer][eigenmode][rgsaddle][force_calls]") {
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_XTSCI;
  ParametersLoadAccess::optimizer_options(params).xtsci.method = "fire";
  const double e0 = matter->getPotentialEnergy();
  const size_t before = pot->forceCallCounter;
  XtsciMinMode modeSolver(matter, params, pot);
  modeSolver.compute(matter, mode);
  // The centre is read from its cache and the probes run on a copy, so
  // the host centre is still evaluated and no call went to it.
  REQUIRE_FALSE(matter->needsForceUpdate());
  REQUIRE(matter->getPotentialEnergy() == e0);
  REQUIRE(modeSolver.totalForceCalls ==
          static_cast<long>(pot->forceCallCounter - before));
}

#if RGSADDLE_ABI_MINOR >= 81
TEST_CASE("XtsciMinMode uses analytic HVP without finite-difference probes",
          "[dimer][eigenmode][rgsaddle][hvp]") {
  rgsaddle_version_t stamp{};
  REQUIRE(rgsaddle_abi_stamp(&stamp) == RGSADDLE_OK);
  if (stamp.minor < 81) {
    return;
  }

  // Quadratic saddle E = -1.5 x^2 + 2.0 y^2 + 3.0 z^2 with non-unit mass
  // m = 4.0: Cartesian Hessian is diag(-3, 4, 6), mass-weighted Hessian is
  // diag(-0.75, 1.0, 1.5). Lanczos via rgsaddle_minmode_set_hvp must recover
  // the exact Cartesian lowest eigenvalue -3.0 with zero FD force calls.
  class QuadraticHvpPot final : public eonc::Potential {
  public:
    QuadraticHvpPot() : Potential(PotType::UNKNOWN) {}
    mutable size_t hvpCalls{0};

    void force(long nAtoms, const double *positions, const int *atomicNrs,
               double *forces, double *energy, double *variance,
               const double *box) override {
      static_cast<void>(nAtoms);
      static_cast<void>(atomicNrs);
      static_cast<void>(box);
      const double x = positions[0];
      const double y = positions[1];
      const double z = positions[2];
      forces[0] = 3.0 * x;
      forces[1] = -4.0 * y;
      forces[2] = -6.0 * z;
      *energy = -1.5 * x * x + 2.0 * y * y + 3.0 * z * z;
      if (variance != nullptr) {
        *variance = 0.0;
      }
    }

    bool supportsMassWeightedHessianVectorProduct() const noexcept override {
      return true;
    }

    VectorXd massWeightedHessianVectorProduct(
        const Matter &matter, const VectorXd &direction,
        const VectorXi &freeAtoms) override {
      ++hvpCalls;
      VectorXd out = VectorXd::Zero(direction.size());
      for (Eigen::Index k = 0; k < freeAtoms.size(); ++k) {
        const double invM = 1.0 / matter.getMass(freeAtoms(k));
        out(3 * k + 0) = (-3.0 * invM) * direction(3 * k + 0);
        out(3 * k + 1) = (4.0 * invM) * direction(3 * k + 1);
        out(3 * k + 2) = (6.0 * invM) * direction(3 * k + 2);
      }
      return out;
    }
  };

  Parameters params;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_LANCZOS;
  ParametersLoadAccess::hessian_options(params).fd_scheme = "analytic";
  ParametersLoadAccess::lanczos_options(params).max_iterations = 10;
  ParametersLoadAccess::lanczos_options(params).tolerance = 1e-8;
  ParametersLoadAccess::lanczos_options(params).quit_early = false;

  auto hvpPot = std::make_shared<QuadraticHvpPot>();
  auto saddle = std::make_shared<Matter>(hvpPot, params);
  saddle->resize(1);
  saddle->setAtomicNr(0, 1);
  saddle->setMass(0, 4.0);
  saddle->setCell(Matrix3d::Identity() * 20.0);
  AtomMatrix pos(1, 3);
  pos << 0.0, 0.0, 0.0;
  saddle->setPositions(pos);
  // Pre-evaluate centre so compute() hands the cached gradient to rgsaddle.
  static_cast<void>(saddle->getForces());

  AtomMatrix seed(1, 3);
  seed << 0.5, 0.6, 0.6;
  seed.normalize();

  const size_t forceCallsBefore = hvpPot->forceCallCounter;
  XtsciMinMode modeSolver(saddle, params, hvpPot);
  modeSolver.compute(saddle, seed);

  REQUIRE(hvpPot->hvpCalls > 0);
  REQUIRE(hvpPot->forceCallCounter == forceCallsBefore);
  REQUIRE(modeSolver.getEigenvalue() == Catch::Approx(-3.0).margin(1e-8));
  REQUIRE(std::abs(modeSolver.getEigenvector()(0, 0)) ==
          Catch::Approx(1.0).margin(1e-6));
}
#endif
#endif

} /* namespace tests */
