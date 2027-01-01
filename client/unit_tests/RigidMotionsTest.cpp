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
#include "eon/RigidMotions.h"
#include "catch2/catch_amalgamated.hpp"
#include "eon/GeometryAnalysis.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/ObjectiveFunction.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"

#include <cmath>
#include <initializer_list>
#include <memory>
#include <string>

using namespace eonc;
using Catch::Matchers::WithinAbs;

namespace {

Parameters morse(bool project) {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  auto &opts = ParametersLoadAccess::optimizer_options(params);
  opts.method = OptType::LBFGS;
  opts.converged_force = 1.0e-4;
  opts.convergence_metric = "norm";
  opts.max_iterations = 500;
  opts.max_move = 0.1;
  opts.lbfgs.project_rigid = project;
  return params;
}

AtomMatrix tetrahedron() {
  AtomMatrix x(4, 3);
  x << 13.60, 13.45, 13.55, //
      13.50, 11.50, 11.42,  //
      11.55, 13.52, 11.60,  //
      11.38, 11.47, 13.58;
  return x;
}

Matter cluster(const Parameters &params, const AtomMatrix &x, double box,
               bool periodic, std::initializer_list<int> frozen = {}) {
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::MORSE_PT, params));
  Matter matter(pot, params);
  matter.resize(x.rows());
  matter.setCell(Matrix3d::Identity() * box);
  matter.setPeriodic(periodic);
  for (long i = 0; i < x.rows(); ++i) {
    matter.setAtomicNr(i, 78);
    matter.setMass(i, 195.084);
  }
  matter.setPositions(x);
  for (const int i : frozen) {
    matter.setFixed(i, 1);
  }
  return matter;
}

// Thirty-two atoms of a face-centred cubic crystal, each a little off its
// site.
AtomMatrix crystal(double a) {
  AtomMatrix x(32, 3);
  const double sites[4][3] = {{0, 0, 0}, {.5, .5, 0}, {.5, 0, .5}, {0, .5, .5}};
  long n = 0;
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      for (int k = 0; k < 2; ++k) {
        for (const auto &site : sites) {
          x.row(n) << (i + site[0]) * a, (j + site[1]) * a, (k + site[2]) * a;
          for (int axis = 0; axis < 3; ++axis) {
            x(n, axis) += 0.5 + 0.1 * std::sin(1.7 * (3.0 * n + axis) + 0.4);
          }
          ++n;
        }
      }
    }
  }
  return x;
}

double relaxed(const AtomMatrix &x, double box, bool periodic, bool project,
               std::initializer_list<int> frozen = {}) {
  const Parameters params = morse(project);
  Matter matter = cluster(params, x, box, periodic, frozen);
  REQUIRE(matter.relax(true));
  return matter.getPotentialEnergy();
}

// A force field of its own for the removal rule.
class FieldObjective final : public ObjectiveFunction {
public:
  FieldObjective(const Parameters &params, Matter &matter, VectorXd force)
      : ObjectiveFunction(params),
        m_matter{matter},
        m_force{std::move(force)} {}
  double getEnergy() override { return 0.0; }
  VectorXd getGradient(bool) override { return -m_force; }
  void setPositions(const VectorXd &x) override { m_matter.setPositionsV(x); }
  VectorXd getPositions() override { return m_matter.getPositionsV(); }
  int degreesOfFreedom() override {
    return static_cast<int>(3 * m_matter.numberOfAtoms());
  }
  bool isConverged() override { return m_force.norm() < 1.0e-3; }
  double getConvergence() override { return m_force.norm(); }
  VectorXd difference(const VectorXd &a, const VectorXd &b) override {
    return a - b;
  }
  RigidMotions rigidMotions() override {
    return eonc::rigidMotions(m_matter, false);
  }

private:
  Matter &m_matter;
  VectorXd m_force;
};

} // namespace

TEST_CASE("frozen atoms hold the rigid motions that would move them",
          "[rigid]") {
  const Parameters params = morse(true);
  const AtomMatrix x = tetrahedron();

  const RigidMotions open = rigidMotions(cluster(params, x, 25.0, false), true);
  CHECK(open.shifts.cols() == 3);
  CHECK(open.turns.cols() == 3);
  CHECK_FALSE(open.held);

  const RigidMotions one =
      rigidMotions(cluster(params, x, 25.0, false, {0}), false);
  CHECK(one.shifts.cols() == 0);
  CHECK(one.turns.cols() == 3);
  CHECK(one.turns.topRows(3).isZero(0.0));
  CHECK((one.turns.transpose() * one.turns).isIdentity(1e-12));

  const RigidMotions two =
      rigidMotions(cluster(params, x, 25.0, false, {0, 1}), true);
  CHECK(two.shifts.cols() == 0);
  REQUIRE(two.turns.cols() == 1);
  CHECK(two.turns.rows() == 6);
  // The turn about the line through the two moves an atom at a right angle
  // to that line.
  const Eigen::Vector3d line = (x.row(1) - x.row(0)).transpose();
  CHECK_THAT(two.turns.col(0).head<3>().dot(line), WithinAbs(0.0, 1e-9));

  const RigidMotions three =
      rigidMotions(cluster(params, x, 25.0, false, {0, 1, 2}), true);
  CHECK(three.shifts.cols() == 0);
  CHECK(three.turns.cols() == 0);
}

TEST_CASE("an atom frozen along one axis keeps the motions of the others",
          "[rigid]") {
  const Parameters params = morse(true);
  Matter matter = cluster(params, tetrahedron(), 25.0, true);
  matter.setFixed(2, 1, 1);
  const RigidMotions motions = rigidMotions(matter, true);
  CHECK(motions.held);
  CHECK(motions.shifts.rows() == 12);
  CHECK(motions.shifts.cols() == 2);
  CHECK(motions.shifts.row(7).isZero(0.0));
  CHECK(motions.turns.row(7).isZero(0.0));
}

TEST_CASE("the removal of a free molecule is the one of projectOutRotTrans",
          "[rigid]") {
  const Parameters params = morse(true);
  for (const bool periodic : {false, true}) {
    Matter matter = cluster(params, tetrahedron(), 25.0, periodic);
    FieldObjective objective(params, matter, matter.getForcesV());
    RigidRemoval removal(true);
    removal.prepare(objective);
    CHECK(removal.kind() == RigidRemoval::Kind::ShiftsAndTurns);
    VectorXd step = VectorXd::LinSpaced(12, -0.3, 0.7);
    VectorXd reference = step;
    removal.apply(step);
    eonc::geometry::projectOutRotTrans(reference, matter.getPositions());
    CHECK(step == reference);
  }
}

TEST_CASE("a minimization without rigid motions reaches the minimum",
          "[rigid]") {
  const AtomMatrix x = tetrahedron();
  const double a = 3.97;

  SECTION("frozen atoms") {
    CHECK_THAT(relaxed(x, 25.0, true, true, {0}),
               WithinAbs(relaxed(x, 25.0, true, false, {0}), 1e-6));
    CHECK_THAT(relaxed(x, 25.0, true, true, {0, 1}),
               WithinAbs(relaxed(x, 25.0, true, false, {0, 1}), 1e-6));
    CHECK_THAT(relaxed(x, 25.0, true, true, {0, 1, 2}),
               WithinAbs(relaxed(x, 25.0, true, false, {0, 1, 2}), 1e-6));
  }
  SECTION("a crystal") {
    CHECK_THAT(relaxed(crystal(a), 2.0 * a, true, true),
               WithinAbs(relaxed(crystal(a), 2.0 * a, true, false), 1e-6));
  }
  SECTION("a molecule across the cell boundary") {
    const AtomMatrix shifted = x.array() - 12.5;
    CHECK_THAT(relaxed(shifted, 25.0, true, true),
               WithinAbs(relaxed(x, 25.0, true, true), 1e-6));
  }
}

TEST_CASE("shifts and turns stay in once they are most of the force",
          "[rigid]") {
  const Parameters params = morse(true);
  Matter matter = cluster(params, tetrahedron(), 25.0, true);
  const RigidMotions motions = rigidMotions(matter, true);
  const VectorXd shift = motions.shifts.col(2);
  const VectorXd turn = motions.turns.col(0);
  const VectorXd inner = matter.getForcesV().normalized();
  const auto after = [&](RigidRemoval &removal, const VectorXd &force) {
    FieldObjective objective(params, matter, force);
    removal.prepare(objective);
    return removal.kind();
  };
  using Kind = RigidRemoval::Kind;

  RigidRemoval turned(true);
  CHECK(after(turned, inner + 0.5 * turn) == Kind::ShiftsAndTurns);
  CHECK(after(turned, inner + 2.0 * turn) == Kind::Shifts);
  CHECK(after(turned, inner) == Kind::Shifts);

  RigidRemoval shifted(true);
  CHECK(after(shifted, inner + 0.5 * shift) == Kind::ShiftsAndTurns);
  CHECK(after(shifted, inner + 2.0 * shift) == Kind::Other);
  VectorXd step = shift + turn + inner;
  shifted.apply(step);
  CHECK((step - shift - inner).norm() < 1e-9);

  RigidRemoval off(false);
  CHECK(after(off, inner) == Kind::None);
}

TEST_CASE("a band with a frozen atom keeps all its motions", "[rigid]") {
  const Parameters params = morse(true);
  const Matter open = cluster(params, tetrahedron(), 25.0, true);
  const Matter held = cluster(params, tetrahedron(), 25.0, true, {0});
  const RigidMotions both = rigidMotions({&open, &open});
  CHECK(both.shifts.rows() == 24);
  CHECK(both.shifts.cols() == 3);
  CHECK(both.turns.cols() == 3);
  const RigidMotions one = rigidMotions({&open, &held});
  CHECK(one.shifts.cols() == 0);
  CHECK(one.turns.cols() == 0);
}
