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
#include "eon/potentials/RgpotAdapter/ResultCache.h"

#include <chrono>
#include <filesystem>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// Guards the RgpotAdapter + parameter mapping for every migrated arm: the
// same pinned numbers as the pre-migration in-tree kernels, evaluated
// through helpers::makePotential exactly as jobs do. Kernel numerics
// themselves are pinned upstream in rgpot's own test suite.

TEST_CASE("Adapter LJ matches the pinned reference", "[pot][rgpot-adapter]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("reactant.con"));

  REQUIRE(matter->getPeriodic());
  REQUIRE(matter->getPotentialEnergy() ==
          Catch::Approx(-39.965351).epsilon(1e-4));
  REQUIRE(matter->getForces().rowwise().norm().maxCoeff() ==
          Catch::Approx(0.004704).epsilon(1e-2));
}

TEST_CASE("Adapter LJCluster matches the pinned reference",
          "[pot][rgpot-adapter]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential =
      PotType::LJCLUSTER;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("reactant.con"));

  REQUIRE_FALSE(matter->getPeriodic());
  REQUIRE(matter->getPotentialEnergy() ==
          Catch::Approx(-39.965379).epsilon(1e-4));
  AtomMatrix pos = matter->getPositionsCopy();
  pos(0, 2) = -1.0e-6;
  matter->setPositions(pos);
  REQUIRE(matter->getPositions()(0, 2) == Catch::Approx(-1.0e-6).margin(1e-12));
}

TEST_CASE("Adapter Morse evaluates and reports per-instance reentrancy",
          "[pot][rgpot-adapter]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));

  // rgpot 3.6 and later keep a pair list inside the kernel, so every
  // thread takes its own instance.
  REQUIRE_FALSE(pot->isThreadSafe());
  REQUIRE_FALSE(pot->isSharedInstanceThreadSafe());
  REQUIRE(pot->needsPerImageInstance());

  auto matter = std::make_shared<Matter>(pot, params);
  matter->con2matter(std::string("reactant.con"));
  REQUIRE(std::isfinite(matter->getPotentialEnergy()));
  REQUIRE(matter->getForces().allFinite());
}

TEST_CASE("Energy, forces and stress do not depend on the sign of an edge",
          "[pot][rgpot-adapter][cell]") {
  const PotType type = GENERATE(PotType::LJ, PotType::MORSE_PT);
  const int negative = GENERATE(range(1, 8));
  CAPTURE(static_cast<int>(type), negative);
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = type;
  ParametersLoadAccess::potential_options(params).pairCutoff = 4.0;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  Matter plain(pot, params);
  plain.resize(3);
  AtomMatrix pos(3, 3);
  pos << -0.5, -0.4, -0.3, -9.0, -10.2, -10.9, -2.4, -1.1, -11.5;
  Matrix3d cell = Matrix3d::Zero();
  cell.diagonal() << 10.0, 11.0, 12.0;
  for (long i = 0; i < 3; ++i) {
    plain.setAtomicNr(i, 78);
    plain.setMass(i, 195.0);
  }
  plain.setCell(cell);
  plain.setPositions(pos);
  Matter turned(plain);
  for (int k = 0; k < 3; ++k) {
    if (negative & (1 << k)) {
      cell(k, k) *= -1.0;
    }
  }
  turned.setCell(cell);
  turned.setPositions(pos);

  const double energy = plain.getPotentialEnergy();
  const AtomMatrix forces = plain.getForces();
  const Matrix3d stress = plain.cauchyStress();
  REQUIRE(std::abs(energy) > 1e-3);
  REQUIRE(stress.norm() > 1e-6);
  REQUIRE_THAT(turned.getPotentialEnergy(),
               Catch::Matchers::WithinRel(energy, 1e-12));
  REQUIRE(turned.getForces().isApprox(forces, 1e-10));
  REQUIRE(turned.cauchyStress().isApprox(stress, 1e-10));
  REQUIRE(turned.getCell() == cell);

  // The raw entry point takes the same cell.
  const auto [rawEnergy, rawForces] =
      pot->get_ef(turned.getPositions(), turned.getAtomicNrs(), cell);
  REQUIRE_THAT(rawEnergy, Catch::Matchers::WithinRel(energy, 1e-12));
}

TEST_CASE("Adapter ZBL maps config.ini cutoffs through",
          "[pot][rgpot-adapter]") {
  auto evalWithCutoffs = [](double cutInner, double cutGlobal) {
    Parameters params;
    ParametersLoadAccess::potential_options(params).potential = PotType::ZBL;
    ParametersLoadAccess::zbl_options(params).cut_inner = cutInner;
    ParametersLoadAccess::zbl_options(params).cut_global = cutGlobal;
    auto pot =
        eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
    auto matter = std::make_shared<Matter>(pot, params);
    REQUIRE(eonc::io::io_ok(matter->con2matter(std::string("reactant.con"))));
    return matter->getPotentialEnergy();
  };

  // Use two distinct non-default cutoff pairs that span actual pair distances
  // in reactant.con so ignoring cut_inner/cut_global fails this check.
  const double eShort = evalWithCutoffs(0.8, 1.2);
  const double eWide = evalWithCutoffs(1.5, 3.0);
  REQUIRE(std::isfinite(eShort));
  REQUIRE(std::isfinite(eWide));
  REQUIRE(eWide > 0.0);
  REQUIRE(eWide != Catch::Approx(eShort).epsilon(1e-6));
}

// A batch of one repeated system passes even when an implementation
// evaluates the first system and broadcasts the answer, so the two systems
// here differ. LJ takes the default per-system loop rather than a native
// batch, which is the arm every migrated kernel inherits.
TEST_CASE("Adapter forceBatch agrees with per-system force calls",
          "[pot][rgpot-adapter]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));

  // Checked, because the displacement below indexes the first atom: an
  // unread file would leave an empty matrix and turn this into a segfault
  // instead of a failure naming the missing input.
  Matter m0(pot, params);
  REQUIRE(eonc::io::io_ok(m0.con2matter(std::string("reactant.con"))));
  Matter m1(pot, params);
  REQUIRE(eonc::io::io_ok(m1.con2matter(std::string("reactant.con"))));
  AtomMatrix displaced = m1.getPositionsCopy();
  displaced(0, 0) += 0.15;
  m1.setPositions(displaced);

  const long nAtoms = m0.numberOfAtoms();
  const auto nrs0 = m0.getAtomicNrs();
  const auto nrs1 = m1.getAtomicNrs();
  const auto cell0 = m0.getCell();
  const auto cell1 = m1.getCell();
  const AtomMatrix pos0 = m0.getPositionsCopy();
  const AtomMatrix pos1 = m1.getPositionsCopy();

  AtomMatrix singleF0 = AtomMatrix::Zero(nAtoms, 3);
  AtomMatrix singleF1 = AtomMatrix::Zero(nAtoms, 3);
  double singleU0{0}, singleU1{0}, var{0};
  pot->force(nAtoms, pos0.data(), nrs0.data(), singleF0.data(), &singleU0, &var,
             cell0.data());
  pot->force(nAtoms, pos1.data(), nrs1.data(), singleF1.data(), &singleU1, &var,
             cell1.data());
  // The displacement has to matter, or the comparison below is vacuous.
  REQUIRE(singleU0 != Catch::Approx(singleU1));

  AtomMatrix batchF0 = AtomMatrix::Zero(nAtoms, 3);
  AtomMatrix batchF1 = AtomMatrix::Zero(nAtoms, 3);
  const double *positions[2] = {pos0.data(), pos1.data()};
  const int *atomicNrs[2] = {nrs0.data(), nrs1.data()};
  double *forces[2] = {batchF0.data(), batchF1.data()};
  const double *boxes[2] = {cell0.data(), cell1.data()};
  double energies[2] = {0.0, 0.0};
  double variances[2] = {0.0, 0.0};
  pot->forceBatch(2, nAtoms, positions, atomicNrs, forces, energies, variances,
                  boxes);

  REQUIRE(energies[0] == Catch::Approx(singleU0));
  REQUIRE(energies[1] == Catch::Approx(singleU1));
  REQUIRE((batchF0 - singleF0).cwiseAbs().maxCoeff() < 1e-10);
  REQUIRE((batchF1 - singleF1).cwiseAbs().maxCoeff() < 1e-10);
}

#ifdef RGPOT_HAS_CACHE
TEST_CASE("A reopened rgpot result cache serves a scalar result to a batch",
          "[pot][rgpot-adapter]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(params));
  auto &provider = dynamic_cast<eonc::RgpotCacheProvider &>(*pot);
  const auto db =
      std::filesystem::temp_directory_path() /
      ("eon-rgpot-" +
       std::to_string(
           std::chrono::steady_clock::now().time_since_epoch().count()));
  Matter m(pot, params);
  REQUIRE(eonc::io::io_ok(m.con2matter(std::string("reactant.con"))));
  const auto positions = m.getPositionsCopy();
  const auto numbers = m.getAtomicNrs();
  const auto cell = m.getCell();
  AtomMatrix force(m.numberOfAtoms(), 3), batchForce(m.numberOfAtoms(), 3);
  double energy{}, batchEnergy{};
  {
    eonc::ScopedRgpotCache cache(provider, db.string());
    pot->force(m.numberOfAtoms(), positions.data(), numbers.data(),
               force.data(), &energy, nullptr, cell.data());
    REQUIRE(cache.counts().computed == 1);
    REQUIRE(cache.counts().served == 0);
  }
  {
    eonc::ScopedRgpotCache cache(provider, db.string());
    const double *pos[] = {positions.data()}, *boxes[] = {cell.data()};
    const int *species[] = {numbers.data()};
    double *forces[] = {batchForce.data()};
    pot->forceBatch(1, m.numberOfAtoms(), pos, species, forces, &batchEnergy,
                    nullptr, boxes);
    REQUIRE(batchEnergy == energy);
    REQUIRE(batchForce == force);
    REQUIRE(cache.counts().computed == 0);
    REQUIRE(cache.counts().served == 1);
  }
  std::filesystem::remove_all(db);
}
#endif

} /* namespace tests */
