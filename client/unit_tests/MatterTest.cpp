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
#include "TestUtils.hpp"
#include "eon/HelperFunctions.h"

#include "../ForEachImage.h"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ForceNorm.h"
#include "eon/MonteCarlo.h"
#include "eon/OHTSTJob.h"
#include "eon/Parameters.h"
#include "eon/PotCapabilities.h"
#include "eon/Potential.h"
#include "eon/Prefactor.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <filesystem>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace Catch::Matchers;
using eonc::Potential;

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// Helper to create an LJ Matter loaded from reactant.con (13-atom H cluster)
// Matter keeps a pointer to the Parameters it was built with, so those
// Parameters live as long as the Matter; the caller gets a copy.
static std::pair<std::shared_ptr<Matter>, Parameters> makeLJCluster() {
  auto params = std::make_shared<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, *params));
  std::shared_ptr<Matter> m(new Matter(std::move(pot), *params),
                            [params](Matter *owned) { delete owned; });
  m->con2matter(std::string("reactant.con"));
  return {m, *params};
}

TEST_CASE("Matter takes exclusive Potential ownership", "[MatterTest]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto owned = eonc::helpers::makePotential(PotType::LJ, params);
  Potential *raw = owned.get();
  REQUIRE(raw != nullptr);
  Matter a(std::move(owned), params);
  REQUIRE(owned == nullptr);
  REQUIRE(a.holdsExclusivePotential());
  {
    Matter b(a);
    REQUIRE_FALSE(a.holdsExclusivePotential());
    REQUIRE(b.getPotential().get() == raw);
    REQUIRE(a.getPotential().get() == raw);
  }
  REQUIRE(a.getPotential().get() == raw);
  REQUIRE(a.getPotential().use_count() == 2);
  REQUIRE(std::isfinite(a.getPotentialEnergy()));
}

TEST_CASE("A requested cancel stops the next force and relax", "[MatterTest]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto owned = eonc::helpers::makePotential(PotType::LJ, params);
  Matter matter(std::move(owned), params);
  matter.con2matter(std::string("reactant.con"));
  CancelToken token;
  matter.setCancelToken(token);
  const double energy = matter.getPotentialEnergy();
  REQUIRE(std::isfinite(energy));
  token.request();
  REQUIRE_THROWS_AS(matter.getPotentialEnergy(), JobCancelled);
  token.reset();
  REQUIRE(std::isfinite(matter.getPotentialEnergy()));
  token.request();
  REQUIRE_THROWS_AS(eonc::helpers::relaxMatter(matter, params, true),
                    JobCancelled);
}

TEST_CASE("TestCell", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  // neb_morse reactant.con has a ~102x103x103 cell
  REQUIRE(m1->getCell()(0, 0) > 100.0);
  REQUIRE(m1->getCell()(1, 1) > 100.0);
  REQUIRE(m1->getCell()(2, 2) > 100.0);
}

TEST_CASE("SetGetAtomicNrs", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  // 13 hydrogen atoms
  REQUIRE(m1->numberOfAtoms() == 13);
  auto nrs = m1->getAtomicNrs();
  for (int i = 0; i < 13; i++) {
    REQUIRE(nrs(i) == 1);
  }

  // Double all atomic numbers
  auto nrs2 = nrs;
  for (auto &n : nrs2) {
    n *= 2;
  }
  m1->setAtomicNrs(nrs2);
  auto result = m1->getAtomicNrs();
  for (int i = 0; i < 13; i++) {
    REQUIRE(result(i) == 2);
  }
}

TEST_CASE("surface epoch busts energy cache at identical positions",
          "[MatterTest][epoch]") {
  auto [m1, params] = makeLJCluster();

  const double e1 = m1->getPotentialEnergy();
  const long c1 = m1->getForceCalls();
  REQUIRE(std::isfinite(e1));
  const double e2 = m1->getPotentialEnergy();
  REQUIRE(m1->getForceCalls() == c1);
  REQUIRE(e2 == e1);

  m1->setSurfaceEpoch(1);
  REQUIRE(m1->needsForceUpdate());
  const double e3 = m1->getPotentialEnergy();
  REQUIRE(m1->getForceCalls() == c1 + 1);
  REQUIRE(e3 == e1);
  REQUIRE_FALSE(m1->needsForceUpdate());

  m1->setSurfaceEpoch(1);
  REQUIRE(m1->getForceCalls() == c1 + 1);
}

class EpochBumpPot : public Potential {
public:
  EpochBumpPot()
      : Potential(PotType::UNKNOWN) {}
  void force(long nAtoms, const double *, const int *, double *forces,
             double *energy, double *variance, const double *) override {
    *energy = 1.0 + static_cast<double>(epoch_);
    if (variance) {
      *variance = 10.0 + static_cast<double>(epoch_);
    }
    if (forces) {
      std::fill(forces, forces + 3 * nAtoms, 0.0);
    }
  }
  [[nodiscard]] unsigned long long surfaceEpoch() const noexcept override {
    return epoch_;
  }
  void bump() { ++epoch_; }

private:
  unsigned long long epoch_{0};
};

TEST_CASE("potential surfaceEpoch busts Matter cache at identical positions",
          "[MatterTest][epoch]") {
  Parameters params;
  auto pot = std::make_shared<EpochBumpPot>();
  Matter m(pot, params);
  m.resize(1);
  m.setAtomicNrs(Eigen::VectorXi::Constant(1, 1));
  AtomMatrix pos = AtomMatrix::Zero(1, 3);
  m.setPositions(pos);

  const double e1 = m.getPotentialEnergy();
  const long c1 = m.getForceCalls();
  REQUIRE(e1 == 1.0);
  REQUIRE(m.getPotentialEnergy() == e1);
  REQUIRE(m.getForceCalls() == c1);

  pot->bump();
  REQUIRE(m.needsForceUpdate());
  REQUIRE(m.getPotentialEnergy() == 2.0);
  REQUIRE(m.getForceCalls() == c1 + 1);
}

TEST_CASE("potential surfaceEpoch busts Matter variance cache",
          "[MatterTest][epoch][variance]") {
  Parameters params;
  auto pot = std::make_shared<EpochBumpPot>();
  Matter m(pot, params);
  m.resize(1);
  m.setAtomicNrs(Eigen::VectorXi::Constant(1, 1));
  m.setPositions(AtomMatrix::Zero(1, 3));

  const double v1 = m.getEnergyVariance();
  const long c1 = m.getForceCalls();
  REQUIRE(v1 == 10.0);
  REQUIRE(m.getEnergyVariance() == v1);
  REQUIRE(m.getForceCalls() == c1);

  pot->bump();
  REQUIRE(m.needsForceUpdate());
  REQUIRE(m.getEnergyVariance() == 11.0);
  REQUIRE(m.getForceCalls() == c1 + 1);
}

TEST_CASE("SetPotential changes energy", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();

  double e_lj = m1->getPotentialEnergy();
  REQUIRE(std::isfinite(e_lj));
  REQUIRE(e_lj < 0.0); // LJ cluster has negative binding energy

  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  auto pot_morse = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::MORSE_PT, params));
  REQUIRE(m1->getPotential() != pot_morse);
  m1->setPotential(pot_morse);

  double e_morse = m1->getPotentialEnergy();
  REQUIRE(std::isfinite(e_morse));
  REQUIRE(e_lj != e_morse);
}

TEST_CASE("PBC wrapping brings displaced atom back into cell",
          "[MatterTest][pbc]") {
  auto [m1, params] = makeLJCluster();

  auto cell = m1->getCell();
  auto origPos = m1->getPositions();

  // Displace atom 0 far outside the cell
  auto pos = m1->getPositionsCopy();
  pos(0, 0) += cell(0, 0) * 3.0;
  pos(0, 1) += cell(1, 1) * 2.0;
  m1->setPositions(pos);

  auto wrappedPos = m1->getPositions();
  for (int axis = 0; axis < 3; axis++) {
    REQUIRE(wrappedPos(0, axis) >= -0.01);
    REQUIRE(wrappedPos(0, axis) < cell(axis, axis) + 0.01);
  }
}

TEST_CASE("Copy constructor preserves positions, cell, and atomic numbers",
          "[MatterTest][copy]") {
  auto [m1, params] = makeLJCluster();

  Matter m2(*m1);

  REQUIRE(m2.numberOfAtoms() == m1->numberOfAtoms());
  REQUIRE(m2.getPositions().isApprox(m1->getPositions(), 1e-12));
  REQUIRE(m2.getCell().isApprox(m1->getCell(), 1e-12));
  REQUIRE(m2.getAtomicNrs() == m1->getAtomicNrs());
}

TEST_CASE("pbc is identity when periodic is off", "[MatterTest][acc]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter m(pot, params);
  m.resize(2);
  m.setAtomicNr(0, 1);
  m.setAtomicNr(1, 1);
  m.setCell(Matrix3d::Identity() * 20.0);
  m.setPeriodic(false);
  AtomMatrix d(2, 3);
  d << 15.0, 0.0, 0.0, -15.0, 0.0, 0.0;
  AtomMatrix wrapped = m.pbc(d);
  REQUIRE(wrapped.isApprox(d, 1e-12));
}

TEST_CASE("OH-TST symmetry products share rigid-drift removal",
          "[MatterTest][ohtst]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter m(pot, params);
  m.resize(3);
  m.setAtomicNr(0, 1);
  m.setAtomicNr(1, 1);
  m.setAtomicNr(2, 1);
  m.setCell(Matrix3d::Identity() * 10.0);
  m.setPeriodic(true);

  // One minimum-image pass folds the atom past the half-cell and leaves
  // a rigid drift. The fixed point is the localized hop with that drift gone.
  AtomMatrix hopped(3, 3);
  hopped << 4.0, 0.0, 0.0, 4.0, 0.0, 0.0, 6.0, 0.0, 0.0;
  const AtomMatrix once = m.pbc(hopped);
  const Eigen::RowVector3d onceCom = once.colwise().sum() / 3.0;
  REQUIRE(onceCom.norm() > 1.0);

  Eigen::RowVector3d total = Eigen::RowVector3d::Zero();
  const AtomMatrix aligned = minImageRemoveRigidDrift(m, hopped, &total);
  const Eigen::RowVector3d com = aligned.colwise().sum() / 3.0;
  REQUIRE(com.norm() < 1e-12);
  REQUIRE_FALSE(aligned.isApprox(once, 1e-8));
  AtomMatrix expect(3, 3);
  expect << -2.0 / 3.0, 0.0, 0.0, -2.0 / 3.0, 0.0, 0.0, 4.0 / 3.0, 0.0, 0.0;
  REQUIRE(aligned.isApprox(expect, 1e-12));

  AtomMatrix rigid = AtomMatrix::Zero(3, 3);
  rigid.rowwise() += Eigen::RowVector3d(2.0, 0.0, 0.0);
  const AtomMatrix rigidAligned = minImageRemoveRigidDrift(m, rigid, nullptr);
  REQUIRE(rigidAligned.norm() < 1e-12);
  REQUIRE(m.pbc(rigid).norm() > 1.0);
}

TEST_CASE("removeNetForce is skipped for a single free atom",
          "[MatterTest][zjri]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::main_options(params).removeNetForce = true;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter one(pot, params);
  one.resize(1);
  one.setAtomicNr(0, 18);
  AtomMatrix p1(1, 3);
  p1 << 0.1, 0.0, 0.0;
  one.setPositions(p1);
  one.setPeriodic(false);
  REQUIRE_NOTHROW(one.getForces());
  REQUIRE(std::isfinite(one.getForces().norm()));

  Matter pair(pot, params);
  pair.resize(2);
  pair.setAtomicNr(0, 18);
  pair.setAtomicNr(1, 18);
  AtomMatrix p2(2, 3);
  p2 << 0.0, 0.0, 0.0, 2.5, 0.0, 0.0;
  pair.setPositions(p2);
  pair.setPeriodic(false);
  AtomMatrix Fp = pair.getForces();
  REQUIRE(Fp.row(0).norm() > 0.0);
  REQUIRE(Fp.row(1).norm() > 0.0);
}

TEST_CASE("setPositions marks forces stale", "[MatterTest][force_cache]") {
  auto [m1, params] = makeLJCluster();

  double e1 = m1->getPotentialEnergy();
  long calls1 = m1->getForceCalls();
  REQUIRE(calls1 > 0);

  auto pos = m1->getPositionsCopy();
  pos(0, 0) += 0.5;
  m1->setPositions(pos);

  double e2 = m1->getPotentialEnergy();
  long calls2 = m1->getForceCalls();
  REQUIRE(calls2 > calls1);
  REQUIRE(e1 != e2);
}

TEST_CASE("getFree respects per-axis constraints", "[MatterTest][fixed]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixedMask(0, {true, false, false});
  AtomMatrix free = m1->getFree();
  REQUIRE(free(0, 0) == Catch::Approx(0.0));
  REQUIRE(free(0, 1) == Catch::Approx(1.0));
  REQUIRE(free(0, 2) == Catch::Approx(1.0));
  REQUIRE(m1->getFixed(0) == 0);
  REQUIRE(m1->getFixed(0, 0) == 1);
  REQUIRE(m1->getFixed(0, 1) == 0);
}

TEST_CASE("getMassesFree has the atoms of getPositionsFree",
          "[MatterTest][fixed]") {
  auto [m1, params] = makeLJCluster();
  const long atoms = m1->numberOfAtoms();
  for (long atom = 0; atom < atoms; ++atom) {
    m1->setMass(atom, 1.0 + static_cast<double>(atom));
  }
  CHECK(m1->everyAxisFree());
  CHECK((m1->getMassesFree() - m1->getMasses()).norm() == 0.0);

  // An atom that moves along two axes keeps its place in the vector.
  m1->setFixedMask(0, {true, false, false});
  CHECK_FALSE(m1->everyAxisFree());
  REQUIRE(m1->getMassesFree().size() == atoms);
  CHECK((m1->getMassesFree() - m1->getMasses()).norm() == 0.0);

  m1->setFixed(0, 1);
  CHECK_FALSE(m1->everyAxisFree());
  REQUIRE(3 * m1->getMassesFree().size() == m1->getPositionsFreeV().size());
  CHECK((m1->getMassesFree() - m1->getMasses().tail(atoms - 1)).norm() == 0.0);

  m1->setFixed(0, 0);
  CHECK(m1->everyAxisFree());
  CHECK(m1->getMassesFree().size() == atoms);
}

TEST_CASE("setForces persist until positions change", "[MatterTest][hfa4]") {
  auto [m1, params] = makeLJCluster();
  static_cast<void>(m1->getPotentialEnergy());
  AtomMatrix inj = m1->getForces();
  inj.setConstant(0.123);
  m1->setForces(inj);
  AtomMatrix got = m1->getForces();
  const AtomMatrix expect = inj.array() * m1->getFree().array();
  REQUIRE((got - expect).cwiseAbs().maxCoeff() < 1e-12);
}

TEST_CASE("getForces zeroes fixed atoms", "[MatterTest][forces]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);

  auto forces = m1->getForces();
  REQUIRE(forces.row(0).norm() < 1e-10);
  // Free atom forces should be non-zero
  REQUIRE(forces.row(1).norm() > 0.0);
}

TEST_CASE("getForcesFree is const and drops fixed rows",
          "[MatterTest][forces][const]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);
  const Matter &cref = *m1;
  AtomMatrix freeF = cref.getForcesFree();
  REQUIRE(freeF.rows() == m1->numberOfFreeAtoms());
  REQUIRE(freeF.rows() == m1->numberOfAtoms() - 1);
  // All remaining rows should be non-zero for this LJ cluster
  REQUIRE(freeF.row(0).norm() > 0.0);
  // Vector form also works on const Matter (#171)
  VectorXd freeV = cref.getForcesFreeV();
  REQUIRE(freeV.size() == 3 * m1->numberOfFreeAtoms());
  REQUIRE(freeV.norm() > 0.0);
}

TEST_CASE("Matter copy is independent snapshot (#135)",
          "[MatterTest][copy][dynamics_saddle]") {
  // DynamicsSaddleSearch must deep-copy Matter into mdSnapshots; shared
  // ownership would let later MD steps overwrite earlier frames.
  auto [m1, params] = makeLJCluster();
  auto snapshot = std::make_shared<Matter>(*m1);
  auto pos = m1->getPositionsCopy();
  pos(0, 0) += 2.0;
  m1->setPositions(pos);
  REQUIRE(m1->distanceTo(*snapshot) > 1.0);
  REQUIRE(snapshot->compare(*m1) == false);
}

TEST_CASE("setPositionsFree applies PBC like setPositions (#171)",
          "[MatterTest][forces][pbc]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);
  // Displace a free atom far outside the cell along x; free-set path must wrap.
  AtomMatrix freePos = m1->getPositionsFree();
  const double Lx = m1->getCell()(0, 0);
  freePos(0, 0) += 1.5 * Lx;
  m1->setPositionsFree(freePos);
  AtomMatrix all = m1->getPositions();
  // After wrap, every free atom coordinate should be inside a cell-sized box
  // (Legacy fractional [0,1) * L).
  for (long i = 0; i < m1->numberOfAtoms(); ++i) {
    if (m1->getFixed(i)) {
      continue;
    }
    REQUIRE(all(i, 0) >= -1e-6);
    REQUIRE(all(i, 0) < Lx + 1e-6);
  }
}

namespace {
// Minimal pot that refuses PBC (#188).
struct IsolatedMoleculePot final : Potential {
  IsolatedMoleculePot()
      : Potential(PotType::LJ) {}
  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override {
    static_cast<void>(positions);
    static_cast<void>(atomicNrs);
    static_cast<void>(box);
    *energy = 0.0;
    *variance = 0.0;
    for (long i = 0; i < nAtoms * 3; ++i) {
      forces[i] = 0.0;
    }
  }
  [[nodiscard]] bool requiresIsolatedMoleculeLayout() const noexcept override {
    return true;
  }
};
} // namespace

TEST_CASE("isolated molecule pot hard-fails if PBC re-enabled (#188)",
          "[MatterTest][pbc][molecular]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = std::make_shared<IsolatedMoleculePot>();
  Matter m(pot, params);
  // Constructor turns PBC off for isolated-molecule pots.
  REQUIRE_FALSE(m.getPeriodic());
  REQUIRE(eonc::io::io_ok(m.con2matter(std::string("reactant.con"))));
  REQUIRE_NOTHROW(m.getPotentialEnergy());
  // Re-enabling PBC must hard-fail (would tear non-centered molecules).
  m.setPeriodic(true);
  REQUIRE_THROWS_AS(m.getPotentialEnergy(), std::runtime_error);
}

TEST_CASE("PBC displacements match Euclidean images and positions match fmod",
          "[MatterTest][pbc][simd]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter m(pot, params);
  constexpr long n = 67;
  m.resize(n);
  VectorXi z = VectorXi::Ones(n);
  m.setAtomicNrs(z);
  Matrix3d cell = Matrix3d::Zero();
  cell(0, 0) = 4.0;
  cell(1, 1) = 5.0;
  cell(2, 2) = 6.0;
  cell(1, 0) = 0.4;
  m.setCell(cell);
  m.setPeriodic(true);

  AtomMatrix diff(n, 3);
  for (long i = 0; i < n; ++i) {
    for (int axis = 0; axis < 3; ++axis) {
      const double x = static_cast<double>((i * 3 + axis) % 17) - 8.5;
      diff(i, axis) = x + 0.125 * static_cast<double>((i + axis) % 5);
    }
  }
  // Half-bin edges and a value more than one cell negative.
  diff(0, 0) = 0.5 * cell(0, 0);
  diff(1, 1) = -0.5 * cell(1, 1);
  diff(2, 2) = -2.3 * cell(2, 2);

  const Matrix3d inv = cell.inverse();
  const AtomMatrix frac = diff * inv;
  AtomMatrix expect(n, 3);
  std::vector<std::vector<Eigen::RowVector3d>> closest(n);
  for (long i = 0; i < n; ++i) {
    // Fractional wrapping supplies an independent valid radius. Every
    // shorter lattice image lies inside the inverse-column norm bounds.
    Eigen::RowVector3d candidate = frac.row(i);
    candidate.array() -= (candidate.array() + 0.5).floor();
    candidate *= cell;
    double bestSquared = candidate.squaredNorm();
    closest[i].push_back(candidate);
    const double radius = std::sqrt(bestSquared);
    Eigen::Vector3i lower, upper;
    for (int axis = 0; axis < 3; ++axis) {
      const double bound = radius * inv.col(axis).norm();
      lower(axis) = static_cast<int>(std::ceil(frac(i, axis) - bound));
      upper(axis) = static_cast<int>(std::floor(frac(i, axis) + bound));
    }
    for (int a = lower(0); a <= upper(0); ++a)
      for (int b = lower(1); b <= upper(1); ++b)
        for (int c = lower(2); c <= upper(2); ++c) {
          const Eigen::RowVector3d image =
              diff.row(i) - Eigen::RowVector3d(a, b, c) * cell;
          const double squared = image.squaredNorm();
          const double tieRoundoff =
              32.0 * std::numeric_limits<double>::epsilon() *
              std::max(1.0, std::max(squared, bestSquared));
          if (squared < bestSquared - tieRoundoff) {
            bestSquared = squared;
            candidate = image;
            closest[i] = {image};
          } else if (std::abs(squared - bestSquared) <= tieRoundoff &&
                     std::none_of(closest[i].begin(), closest[i].end(),
                                  [&](const auto &other) {
                                    return image.isApprox(other, 1e-12);
                                  })) {
            closest[i].push_back(image);
          }
        }
    expect.row(i) = candidate;
  }
  const AtomMatrix actual = m.pbc(diff);
  AtomMatrix canonicalActual = actual;
  for (long i = 0; i < n; ++i) {
    REQUIRE(actual.row(i).squaredNorm() ==
            Catch::Approx(expect.row(i).squaredNorm()).margin(1e-12));
    if (closest[i].size() > 1) {
      REQUIRE(std::any_of(closest[i].begin(), closest[i].end(),
                          [&](const auto &image) {
                            return actual.row(i).isApprox(image, 1e-12);
                          }));
      canonicalActual.row(i) = expect.row(i);
    }
  }
  REQUIRE(canonicalActual.isApprox(expect, 1e-12));
  const AtomMatrix translations = (actual - diff) * inv;
  REQUIRE(translations.isApprox(translations.array().round().matrix(), 1e-12));

  m.setPbcConvention(eonc::PbcConvention::Legacy);
  m.setPositions(diff);
  AtomMatrix legacy_expect = diff * inv;
  for (long i = 0; i < n; ++i) {
    for (int axis = 0; axis < 3; ++axis) {
      legacy_expect(i, axis) = std::fmod(legacy_expect(i, axis) + 1.0, 1.0);
    }
  }
  legacy_expect = legacy_expect * cell;
  REQUIRE(m.getPositions().isApprox(legacy_expect, 1e-12));
}

TEST_CASE("MinimumImage PBC centers fractional coords",
          "[MatterTest][pbc][convention]") {
  auto [m1, params] = makeLJCluster();
  auto cell = m1->getCell();
  auto pos = m1->getPositionsCopy();
  // Place atom 0 just past +0.5 in fractional x so Legacy keeps it in [0,1)
  // near 1.0 while MinimumImage maps toward the cell origin (negative frac).
  pos(0, 0) = cell(0, 0) * 0.9;
  pos(0, 1) = cell(1, 1) * 0.1;
  pos(0, 2) = cell(2, 2) * 0.1;
  m1->setPositions(pos);

  Matter legacy(*m1);
  legacy.setPbcConvention(eonc::PbcConvention::Legacy);
  // Force re-wrap by setPositions (applies PBC when enabled)
  legacy.setPositions(pos);
  auto legacyPos = legacy.getPositions();

  Matter mic(*m1);
  mic.setPbcConvention(eonc::PbcConvention::MinimumImage);
  mic.setPositions(pos);
  auto micPos = mic.getPositions();

  REQUIRE(legacy.getPbcConvention() == eonc::PbcConvention::Legacy);
  REQUIRE(mic.getPbcConvention() == eonc::PbcConvention::MinimumImage);
  // MinimumImage should differ from Legacy for this placement (0.9 -> -0.1
  // frac)
  REQUIRE((legacyPos.row(0) - micPos.row(0)).norm() > 1e-6);
}

TEST_CASE("getForcesRaw includes fixed atoms", "[MatterTest][forces]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);

  auto rawForces = m1->getForcesRaw();
  auto maskedForces = m1->getForces();
  // Raw should have non-zero on fixed atom
  REQUIRE(rawForces.row(0).norm() > maskedForces.row(0).norm());
}

TEST_CASE("copy construct zeros biasPotential so getBiasForces is defined",
          "[MatterTest][copy]") {
  auto [m1, params] = makeLJCluster();
  // Copy ctor delegates to copy-assign. A garbage biasPotential here is
  // what made pytest on main die at this=0x2020202020200a44.
  Matter copy(*m1);
  REQUIRE_NOTHROW(copy.getBiasForces());
  REQUIRE(copy.getBiasForces().isZero(0.0));
  Matter assigned = *m1;
  assigned = *m1;
  REQUIRE_NOTHROW(assigned.getBiasForces());
  REQUIRE(assigned.getBiasForces().isZero(0.0));
}

TEST_CASE("distanceTo computes correct distance", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  Matter m2(*m1);

  // Same positions = zero distance
  REQUIRE(m1->distanceTo(m2) == Catch::Approx(0.0).margin(1e-10));

  // Displace one atom
  auto pos = m2.getPositionsCopy();
  pos(0, 0) += 1.0;
  m2.setPositions(pos);
  REQUIRE(m1->distanceTo(m2) > 0.0);
}

TEST_CASE("compare identifies identical structures", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  Matter m2(*m1);

  REQUIRE(m1->compare(m2) == true);

  // Displace significantly
  auto pos = m2.getPositionsCopy();
  pos(0, 0) += 5.0;
  m2.setPositions(pos);
  REQUIRE(m1->compare(m2) == false);
}

TEST_CASE("getKineticEnergy returns finite value", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  double KE = m1->getKineticEnergy();
  REQUIRE(std::isfinite(KE));
  REQUIRE(KE >= 0.0); // kinetic energy is non-negative
}

TEST_CASE("relax converges LJ cluster", "[MatterTest][relax]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).converged_force = 0.001;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 50;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.2;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto m1 = std::make_shared<Matter>(pot, params);
  m1->con2matter(std::string("reactant.con"));

  auto pos = m1->getPositionsCopy();
  pos(0, 0) += 0.01;
  m1->setPositions(pos);

  double E_before = m1->getPotentialEnergy();
  bool converged = m1->relax(/*quiet=*/true);
  double E_after = m1->getPotentialEnergy();

  REQUIRE(converged);
  REQUIRE(E_after <= E_before);
  // SVN reference: -39.965352 for relaxed LJ cluster
  REQUIRE(E_after == Catch::Approx(-39.965352).epsilon(1e-4));
}

TEST_CASE("setMasses and distanceTo reject size mismatch", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  VectorXd shortMasses(2);
  shortMasses.setConstant(1.0);
  REQUIRE_THROWS_AS(m1->setMasses(shortMasses), std::invalid_argument);

  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto m2 = std::make_shared<Matter>(pot, params);
  m2->resize(2);
  REQUIRE_THROWS_AS(m1->distanceTo(*m2), std::invalid_argument);
}

TEST_CASE("getAtomicNrsFree matches free atom count", "[MatterTest]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);
  auto zfree = m1->getAtomicNrsFree();
  REQUIRE(zfree.size() == m1->numberOfFreeAtoms());
  REQUIRE(zfree.size() == m1->numberOfAtoms() - 1);
}

TEST_CASE("MonteCarlo uses caller args and leaves fixed atoms still",
          "[MatterTest][montecarlo]") {
  auto [m1, params] = makeLJCluster();
  m1->setFixed(0, true);
  const AtomMatrix before = m1->getPositions();
  const auto cwd = std::filesystem::current_path();
  const auto tmp = std::filesystem::temp_directory_path() / "eon_mc_test";
  std::filesystem::create_directories(tmp);
  std::filesystem::current_path(tmp);
  MonteCarlo mc(m1, params);
  mc.run(8, 50.0, 1e-9);
  std::filesystem::current_path(cwd);
  std::filesystem::remove_all(tmp);
  const AtomMatrix after = m1->getPositions();
  REQUIRE((after.row(0) - before.row(0)).norm() ==
          Catch::Approx(0.0).margin(1e-15));
  REQUIRE((after - before).norm() < 1e-6);
}

TEST_CASE("same-size resize keeps atom ids", "[MatterTest][mtxr]") {
  auto [m1, params] = makeLJCluster();
  const long n = m1->numberOfAtoms();
  for (long i = 0; i < n; ++i) {
    m1->setAtomIndex(i, 700 + i);
  }
  m1->resize(n);
  for (long i = 0; i < n; ++i) {
    REQUIRE(m1->getAtomIndex(i) == 700 + i);
  }
}

TEST_CASE("movedAtomsPct skips atoms fixed in min1",
          "[MatterTest][prefactor]") {
  auto [min1, params] = makeLJCluster();
  auto pot = min1->getPotential();
  auto saddle = std::make_shared<Matter>(pot, params);
  *saddle = *min1;
  auto min2 = std::make_shared<Matter>(pot, params);
  *min2 = *min1;
  min1->setFixed(0, true);
  saddle->setFixed(0, true);
  min2->setFixed(0, true);
  AtomMatrix pos = saddle->getPositions();
  pos.row(1) += AtomMatrix::Constant(1, 3, 0.4).row(0);
  saddle->setPositions(pos);
  ParametersLoadAccess::prefactor_options(params).filter_fraction = 1.0;
  ParametersLoadAccess::prefactor_options(params).within_radius = 0.0;
  VectorXi moved = eonc::Prefactor::movedAtomsPct(params, min1.get(),
                                                  saddle.get(), min2.get());
  for (int i = 0; i < moved.size(); ++i) {
    REQUIRE(moved[i] != 0);
  }
}

TEST_CASE("maxFreeAtomForceNorm masks fully fixed atoms",
          "[MatterTest][maxForce][highway]") {
  const long lengths[] = {0, 1, 2, 3, 4, 5, 7, 8, 13, 17, 31, 32, 33};
  for (long n : lengths) {
    std::vector<double> forces(static_cast<size_t>(3 * std::max(n, 0L)), 0.0);
    std::vector<double> fixed(forces.size(), 0.0);
    double expect = 0.0;
    for (long i = 0; i < n; ++i) {
      const double x = 0.1 * static_cast<double>((i * 3) % 7) - 0.2;
      const double y = 0.05 * static_cast<double>(i % 5);
      const double z = (i % 4 == 0) ? -0.3 : 0.15;
      forces[static_cast<size_t>(3 * i)] = x;
      forces[static_cast<size_t>(3 * i + 1)] = y;
      forces[static_cast<size_t>(3 * i + 2)] = z;
      if (i % 5 == 0) {
        fixed[static_cast<size_t>(3 * i)] = 1.0;
        fixed[static_cast<size_t>(3 * i + 1)] = 1.0;
        fixed[static_cast<size_t>(3 * i + 2)] = 1.0;
      } else if (i % 5 == 1) {
        fixed[static_cast<size_t>(3 * i)] = 1.0;
      }
      if (i % 5 == 0) {
        continue;
      }
      expect = std::max(expect, std::sqrt((x * x + y * y) + z * z));
    }
    const double *fdata = forces.empty() ? nullptr : forces.data();
    const double *mdata = fixed.empty() ? nullptr : fixed.data();
    const double got = eonc::maxFreeAtomForceNorm(fdata, mdata, n);
    REQUIRE(got == Catch::Approx(expect).margin(1e-12));
    const double unmasked = eonc::maxFreeAtomForceNorm(fdata, nullptr, n);
    if (n > 0) {
      REQUIRE(unmasked + 1e-15 >= got);
    } else {
      REQUIRE(unmasked == Catch::Approx(0.0).margin(0.0));
    }
  }
}

TEST_CASE("maxFreeAtomForceNorm returns NaN from any free atom",
          "[MatterTest][maxForce][highway]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const long lengths[] = {1, 2, 3, 4, 5, 7, 8, 13, 17, 31, 32, 33};
  for (long n : lengths) {
    // Every position, so each SIMD lane and the scalar tail see the NaN.
    for (long bad = 0; bad < n; ++bad) {
      std::vector<double> forces(static_cast<size_t>(3 * n), 0.25);
      std::vector<double> fixed(forces.size(), 0.0);
      forces[static_cast<size_t>(3 * bad + 1)] = nan;
      REQUIRE(
          std::isnan(eonc::maxFreeAtomForceNorm(forces.data(), nullptr, n)));
      REQUIRE(std::isnan(
          eonc::maxFreeAtomForceNorm(forces.data(), fixed.data(), n)));
      // A NaN on a fully fixed atom is masked like any other value.
      fixed[static_cast<size_t>(3 * bad)] = 1.0;
      fixed[static_cast<size_t>(3 * bad + 1)] = 1.0;
      fixed[static_cast<size_t>(3 * bad + 2)] = 1.0;
      const double masked =
          eonc::maxFreeAtomForceNorm(forces.data(), fixed.data(), n);
      REQUIRE_FALSE(std::isnan(masked));
    }
  }
}

TEST_CASE("maxForce skips fully fixed atoms and keeps partial atoms",
          "[MatterTest][maxForce]") {
  auto [m1, params] = makeLJCluster();
  const long n = m1->numberOfAtoms();
  REQUIRE(n >= 3);
  AtomMatrix inj = AtomMatrix::Zero(n, 3);
  inj.row(0) << 9.0, 0.0, 0.0;
  inj.row(1) << 3.0, 4.0, 0.0;
  inj.row(2) << 0.0, 3.0, 4.0;
  m1->setFixed(0, true);
  m1->setFixedMask(1, {true, false, true});
  m1->setForces(inj);
  // Atom 0 is fully fixed. Atom 1 keeps only the free y component (4).
  // Atom 2 is free with norm 5.
  REQUIRE(m1->maxForce() == Catch::Approx(5.0).margin(1e-12));
  AtomMatrix raw = AtomMatrix::Zero(n, 3);
  raw.row(0) << 8.0, 0.0, 0.0;
  raw.row(2) << 0.0, 0.0, 1.0;
  REQUIRE(m1->maxFreeAtomForce(raw) == Catch::Approx(1.0).margin(1e-12));
  AtomMatrix bad(n + 1, 3);
  REQUIRE_THROWS_AS(m1->maxFreeAtomForce(bad), std::invalid_argument);
}

namespace {

std::vector<std::shared_ptr<Matter>>
ljPairs(const std::vector<std::shared_ptr<Potential>> &pots,
        const Parameters &params) {
  std::vector<std::shared_ptr<Matter>> systems;
  for (size_t k = 0; k < pots.size(); ++k) {
    auto m = std::make_shared<Matter>(pots[k], params);
    m->resize(2);
    m->setAtomicNrs(Eigen::VectorXi::Constant(2, 1));
    m->setPeriodic(false);
    AtomMatrix pos = AtomMatrix::Zero(2, 3);
    pos(1, 0) = 1.0 + 0.05 * static_cast<double>(k);
    pos(1, 1) = 0.1 * static_cast<double>(k);
    m->setPositions(pos);
    systems.push_back(std::move(m));
  }
  return systems;
}

std::vector<Matter *> raw(const std::vector<std::shared_ptr<Matter>> &v) {
  std::vector<Matter *> out;
  for (const auto &m : v) {
    out.push_back(m.get());
  }
  return out;
}

} // namespace

TEST_CASE("evaluateTogether on the image pool gives each system its serial "
          "result",
          "[MatterTest][parallel]") {
  using eonc::helpers::test::PerImageLJ;
  if (std::thread::hardware_concurrency() == 1) {
    SKIP("image pool needs two hardware threads");
  }
  eonc::detail::ImagePool::instance().ensureThreads(2);
  if (eonc::detail::ImagePool::instance().threads() < 2) {
    SKIP("image pool could not start two worker threads");
  }
  // A short LJ force finishes before a helper wakes, so the caller can
  // record the only id even when the pool has workers. Hold the first
  // arrivals until two distinct threads have entered force().
  struct Arrival {
    std::mutex mu;
    std::condition_variable cv;
    std::set<std::thread::id> ids;
    void operator()() {
      std::unique_lock<std::mutex> lock(mu);
      ids.insert(std::this_thread::get_id());
      cv.notify_all();
      cv.wait_for(lock, std::chrono::seconds(5),
                  [&] { return ids.size() >= 2; });
    }
  };
  auto arrival = std::make_shared<Arrival>();
  Parameters params;
  auto serialThreads = std::make_shared<PerImageLJ::Threads>();
  auto poolThreads = std::make_shared<PerImageLJ::Threads>();
  std::vector<std::shared_ptr<Potential>> serialPots, poolPots;
  for (int k = 0; k < 8; ++k) {
    serialPots.push_back(std::make_shared<PerImageLJ>(serialThreads));
    poolPots.push_back(
        std::make_shared<PerImageLJ>(poolThreads, [arrival] { (*arrival)(); }));
  }
  auto serial = ljPairs(serialPots, params);
  auto pooled = ljPairs(poolPots, params);
  const auto serialRaw = raw(serial);
  const auto pooledRaw = raw(pooled);
  eonc::evaluateTogether(*serialPots.front(), serialRaw, false);
  eonc::evaluateTogether(*poolPots.front(), pooledRaw, true);
  for (size_t k = 0; k < serial.size(); ++k) {
    REQUIRE_FALSE(pooled[k]->needsForceUpdate());
    REQUIRE(pooled[k]->getForceCalls() == 1);
    REQUIRE(pooled[k]->getPotentialEnergy() == serial[k]->getPotentialEnergy());
    REQUIRE(pooled[k]->getForces() == serial[k]->getForces());
  }
  REQUIRE(serialThreads->ids.size() == 1);
  REQUIRE(poolThreads->ids.size() > 1);
}

TEST_CASE("evaluateTogether keeps an instance unsafe to share on one thread",
          "[MatterTest][parallel]") {
  using eonc::helpers::test::PerImageLJ;
  Parameters params;
  auto threads = std::make_shared<PerImageLJ::Threads>();
  auto shared = std::make_shared<PerImageLJ>(threads);
  REQUIRE_FALSE(eonc::potAllowsSharedInstance(*shared));
  std::vector<std::shared_ptr<Potential>> pots(8, shared);
  auto systems = ljPairs(pots, params);
  eonc::evaluateTogether(*shared, raw(systems), true);
  for (const auto &m : systems) {
    REQUIRE_FALSE(m->needsForceUpdate());
  }
  REQUIRE(threads->ids.size() == 1);
  REQUIRE(*threads->ids.begin() == std::this_thread::get_id());
}

TEST_CASE("Matter differences select the Euclidean image in skew cells",
          "[Matter][PBC][MinimumImageLibrary]") {
  Matrix3d cell;
  cell << 1.0, 0.0, 0.0, .9, .2, 0.0, 0.0, 0.0, 1.0;
  AtomMatrix difference(1, 3);
  difference << .931, .098, 0.0;
  const AtomMatrix image = eonc::pbc::apply(difference, cell, cell.inverse());
  REQUIRE(image(0, 0) == Catch::Approx(.031).margin(1e-14));
  REQUIRE(image(0, 1) == Catch::Approx(-.102).margin(1e-14));
  double exhaustive = std::numeric_limits<double>::infinity();
  for (long a = -5; a <= 5; ++a)
    for (long b = -5; b <= 5; ++b)
      for (long c = -5; c <= 5; ++c) {
        const Eigen::RowVector3d shifted = difference.row(0) - a * cell.row(0) -
                                           b * cell.row(1) - c * cell.row(2);
        exhaustive = std::min(exhaustive, shifted.squaredNorm());
      }
  REQUIRE(image.squaredNorm() == Catch::Approx(exhaustive).margin(1e-14));
  AtomMatrix shifted = difference;
  shifted.row(0) += 4 * cell.row(0) - 3 * cell.row(1) + 2 * cell.row(2);
  REQUIRE((eonc::pbc::apply(shifted, cell, cell.inverse()) - image).norm() <
          1e-13);
  const auto legacy = eonc::pbc::applyPositions(
      difference, cell, cell.inverse(), eonc::PbcConvention::Legacy);
  REQUIRE((legacy - difference).norm() < 1e-14);
}

TEST_CASE("Closest-image library preserves orthogonal half-cell ties",
          "[Matter][PBC][MinimumImageLibrary]") {
  const Matrix3d cell = 10.0 * Matrix3d::Identity();
  AtomMatrix difference(1, 3);
  difference << 25.0, -15.0, 5.0;
  const auto image = eonc::pbc::apply(difference, cell, cell.inverse());
  REQUIRE((image.array() + 5.0).matrix().norm() < 1e-14);
}

} /* namespace tests */
