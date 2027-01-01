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
#include "eon/PairHessian.h"
#include "catch2/catch_amalgamated.hpp"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/ObjectiveFunction.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"

#include <memory>
#include <string>

using namespace eonc;

namespace {

Parameters morse(const std::string &step, bool projectRigid) {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  auto &opts = ParametersLoadAccess::optimizer_options(params);
  opts.method = OptType::LBFGS;
  opts.converged_force = 1.0e-4;
  opts.max_iterations = 100;
  opts.max_move = 0.2;
  opts.lbfgs.step = step;
  opts.lbfgs.precon = step == "lbfgs" ? "none" : "pair_full";
  opts.lbfgs.project_rigid = projectRigid;
  return params;
}

// Four Pt atoms near a tetrahedron, the first `frozen` of them frozen.
Matter cluster(const Parameters &params, int frozen) {
  AtomMatrix x(4, 3);
  x << 13.60, 13.45, 13.55, //
      13.50, 11.50, 11.42,  //
      11.55, 13.52, 11.60,  //
      11.38, 11.47, 13.58;
  Matter matter(eonc::helpers::sharePotential(
                    eonc::helpers::makePotential(PotType::MORSE_PT, params)),
                params);
  matter.resize(4);
  matter.setCell(Matrix3d::Identity() * 25.0);
  for (long i = 0; i < 4; ++i) {
    matter.setAtomicNr(i, 78);
    matter.setMass(i, 195.084);
    matter.setFixed(i, i < frozen);
  }
  matter.setPositions(x);
  return matter;
}

// The free atoms of a structure, as a minimization sees them.
class FreeAtoms final : public ObjectiveFunction {
public:
  FreeAtoms(const Parameters &a_params, Matter &a_matter)
      : ObjectiveFunction(a_params),
        m_matter{a_matter} {}
  double getEnergy() override { return m_matter.getPotentialEnergy(); }
  VectorXd getGradient(bool) override { return -m_matter.getForcesFreeV(); }
  void setPositions(const VectorXd &x) override {
    m_matter.setPositionsFreeV(x);
  }
  VectorXd getPositions() override { return m_matter.getPositionsFreeV(); }
  VectorXd getFixedPositions() const override {
    return m_matter.getPositionsFixedV();
  }
  VectorXd getFreeMask() const override { return m_matter.getFreeMaskFreeV(); }
  int degreesOfFreedom() override {
    return static_cast<int>(3 * m_matter.numberOfFreeAtoms());
  }
  bool isConverged() override { return false; }
  double getConvergence() override { return m_matter.maxForce(); }
  VectorXd difference(const VectorXd &a, const VectorXd &b) override {
    return a - b;
  }

private:
  Matter &m_matter;
};

} // namespace

TEST_CASE("the pair Hessian counts the pull of the frozen atoms",
          "[optimizer][pair_hessian]") {
  const int frozen = GENERATE(0, 1, 2, 3);
  CAPTURE(frozen);
  const Parameters params = morse("newton", false);
  Matter matter = cluster(params, frozen);
  FreeAtoms objf(params, matter);
  const VectorXd x = objf.getPositions();
  const Eigen::MatrixXd model =
      pairhess::build(x, "pair_full", PotType::MORSE_PT, 0.0, 1.0, 0.0, objf);

  constexpr double h = 1.0e-4;
  REQUIRE(model.rows() == x.size());
  for (Eigen::Index k = 0; k < x.size(); ++k) {
    CAPTURE(k);
    VectorXd moved = x;
    moved(k) += h;
    objf.setPositions(moved);
    VectorXd column = objf.getGradient(true);
    moved(k) -= 2.0 * h;
    objf.setPositions(moved);
    column = (column - objf.getGradient(true)) / (2.0 * h);
    CHECK((column - model.col(k)).cwiseAbs().maxCoeff() < 1.0e-4);
  }
}

TEST_CASE("bends and torsions of a model Hessian take frozen atoms too",
          "[optimizer][pair_hessian]") {
  const std::string kind = GENERATE(
      std::string("lindh_full"), std::string("fischer"),
      std::string("schlegel"), std::string("swart"), std::string("exp"));
  CAPTURE(kind);
  const Parameters params = morse("newton", false);
  Matter held = cluster(params, 1);
  Matter open = cluster(params, 0);
  FreeAtoms heldObjf(params, held);
  FreeAtoms openObjf(params, open);
  const auto build = [&kind](FreeAtoms &objf) {
    return pairhess::build(objf.getPositions(), kind, PotType::MORSE_PT, 1.0,
                           1.0, 0.0, objf);
  };
  const Eigen::MatrixXd whole = build(openObjf);
  // The free block of the Hessian of all atoms. The small shift of the
  // diagonal depends on its mean.
  CHECK(
      (build(heldObjf) - whole.bottomRightCorner(9, 9)).cwiseAbs().maxCoeff() <
      1.0e-4);
}

TEST_CASE("a step from the pair Hessian keeps a frozen axis",
          "[optimizer][pair_hessian][minimization]") {
  const auto relaxed = [](const Parameters &params) {
    Matter matter = cluster(params, 0);
    matter.setFixedMask(0, {true, false, false});
    matter.setFixedMask(1, {false, true, true});
    const AtomMatrix before = matter.getPositions();
    REQUIRE(matter.relax(/*quiet=*/true));
    const AtomMatrix after = matter.getPositions();
    CHECK(after(0, 0) == before(0, 0));
    CHECK(after(1, 1) == before(1, 1));
    CHECK(after(1, 2) == before(1, 2));
    return matter.getPotentialEnergy();
  };
  const double reference = relaxed(morse("lbfgs", false));
  const std::string step = GENERATE(std::string("newton"), std::string("rfo"));
  CAPTURE(step);
  CHECK(relaxed(morse(step, false)) == Catch::Approx(reference).margin(1.0e-6));
  Parameters preconditioned = morse("lbfgs", false);
  ParametersLoadAccess::optimizer_options(preconditioned).lbfgs.precon = "exp";
  CHECK(relaxed(preconditioned) == Catch::Approx(reference).margin(1.0e-6));
}

TEST_CASE("Newton and RFO steps reach the minimum with frozen atoms",
          "[optimizer][pair_hessian][minimization]") {
  const int frozen = GENERATE(0, 1, 2, 3);
  const std::string step = GENERATE(std::string("newton"), std::string("rfo"));
  const bool projectRigid = GENERATE(false, true);
  CAPTURE(frozen, step, projectRigid);
  const auto relaxed = [frozen](const Parameters &params) {
    Matter matter = cluster(params, frozen);
    REQUIRE(matter.relax(/*quiet=*/true));
    return matter.getPotentialEnergy();
  };
  const double reference = relaxed(morse("lbfgs", false));
  CHECK(relaxed(morse(step, projectRigid)) ==
        Catch::Approx(reference).margin(1.0e-6));
}
