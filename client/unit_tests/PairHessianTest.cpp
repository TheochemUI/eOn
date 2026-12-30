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
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ObjectiveFunction.h"
#include "eon/Parameters.h"

#include <cmath>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

class OpenBoxObjective final : public eonc::ObjectiveFunction {
public:
  explicit OpenBoxObjective(const Parameters &a_params, int a_dof)
      : ObjectiveFunction(a_params),
        m_x{Eigen::VectorXd::Zero(a_dof)} {}
  double getEnergy() override { return 0.0; }
  VectorXd getGradient(bool) override {
    return Eigen::VectorXd::Zero(m_x.size());
  }
  void setPositions(const VectorXd &a_x) override { m_x = a_x; }
  VectorXd getPositions() override { return m_x; }
  int degreesOfFreedom() override { return static_cast<int>(m_x.size()); }
  bool isConverged() override { return true; }
  double getConvergence() override { return 0.0; }
  VectorXd difference(const VectorXd &a_a, const VectorXd &a_b) override {
    return a_a - a_b;
  }

private:
  Eigen::VectorXd m_x;
};

} // namespace

TEST_CASE("PairHessian default cutoff is 2.0 * r_nn", "[pairhess][cutoff]") {
  Parameters params;
  // Two dimers of bond length 1.0 (so every atom has nearest neighbor 1.0 and
  // r_nn == 1.0), separated so atoms 1 and 2 sit at distance 2.2 (strictly
  // between 2.0 * r_nn and 2.5 * r_nn).
  Eigen::VectorXd pos(12);
  pos << 0.0, 0.0, 0.0, // atom 0
      1.0, 0.0, 0.0,    // atom 1
      3.2, 0.0, 0.0,    // atom 2 (d(1,2) = 2.2)
      4.2, 0.0, 0.0;    // atom 3
  OpenBoxObjective objf(params, 12);

  const Eigen::MatrixXd H_default = eonc::pairhess::build(
      pos, "exp", PotType::LJ, 3.0, 1.0, /*rcut_in=*/0.0, objf);
  // Intra-dimer pairs (r = 1.0 < 2.0) have nonzero coupling.
  REQUIRE(H_default.block<3, 3>(0, 3).cwiseAbs().maxCoeff() > 0.5);
  REQUIRE(H_default.block<3, 3>(6, 9).cwiseAbs().maxCoeff() > 0.5);
  // Inter-dimer pair (r = 2.2 >= 2.0 * r_nn) must be excluded by default.
  REQUIRE(H_default.block<3, 3>(3, 6).cwiseAbs().maxCoeff() == 0.0);

  // Explicit rcut_in > 2.2 includes the pair at 2.2.
  const Eigen::MatrixXd H_wide = eonc::pairhess::build(
      pos, "exp", PotType::LJ, 3.0, 1.0, /*rcut_in=*/2.5, objf);
  REQUIRE(H_wide.block<3, 3>(3, 6).cwiseAbs().maxCoeff() > 0.0);

  // A pair at 1.8 (< 2.0 * r_nn) is included under the default cutoff.
  Eigen::VectorXd closer(12);
  closer << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.8, 0.0, 0.0, 3.8, 0.0, 0.0;
  const Eigen::MatrixXd H_close = eonc::pairhess::build(
      closer, "exp", PotType::LJ, 3.0, 1.0, /*rcut_in=*/0.0, objf);
  REQUIRE(H_close.block<3, 3>(3, 6).cwiseAbs().maxCoeff() > 0.0);
}

TEST_CASE("Fischer model Hessian uses full bond length r_nn as r_cov",
          "[pairhess][fischer]") {
  Parameters params;
  const double r_nn = 2.0;

  SECTION("Stretch term at r = r_nn evaluates exp(0) = 1") {
    Eigen::VectorXd pos(6);
    pos << 0.0, 0.0, 0.0, r_nn, 0.0, 0.0;
    OpenBoxObjective objf(params, 6);

    const Eigen::MatrixXd H = eonc::pairhess::build(
        pos, "fischer", PotType::LJ, 1.0, 1.0, /*rcut_in=*/0.0, objf);
    // Off-diagonal block is -k * u * u^T with u = (1, 0, 0) and
    // k = 0.3601 * exp(-1.944 * (r_nn - r_cov)) = 0.3601.
    REQUIRE(-H(0, 3) == Catch::Approx(0.3601).epsilon(1e-12));
    REQUIRE(H(1, 4) == Catch::Approx(0.0).margin(1e-14));
    REQUIRE(H(2, 5) == Catch::Approx(0.0).margin(1e-14));
  }

  SECTION("Bend term at r_ij = r_kj = r_nn uses r_cov = r_nn") {
    // 90-degree bent triatomic: d(0,1) = d(1,2) = 2.0, d(0,2) = 2*sqrt(2) >
    // 1.35 * 2.0 = 2.7 (unbonded). Block (0, 2) comes solely from the bend.
    Eigen::VectorXd pos(9);
    pos << 0.0, r_nn, 0.0, // atom 0
        0.0, 0.0, 0.0,     // atom 1 (central)
        r_nn, 0.0, 0.0;    // atom 2
    OpenBoxObjective objf(params, 9);

    const Eigen::MatrixXd H = eonc::pairhess::build(
        pos, "fischer", PotType::LJ, 1.0, 1.0, /*rcut_in=*/0.0, objf);
    Eigen::Vector3d g[3];
    REQUIRE(eonc::pairhess::angleGrads(pos.segment<3>(0), pos.segment<3>(3),
                                       pos.segment<3>(6), g));
    const double kang_expected = 0.089 + 0.11 * std::pow(r_nn * r_nn, -0.42);
    const Eigen::Matrix3d expected_02 =
        kang_expected * (g[0] * g[2].transpose());
    const Eigen::Matrix3d got_02 = H.block<3, 3>(0, 6);
    REQUIRE((got_02 - expected_02).cwiseAbs().maxCoeff() < 1e-12);
  }
}

TEST_CASE("Fischer torsion includes the full Fischer-Almlof formula",
          "[pairhess][fischer][torsion]") {
  Parameters params;
  const double b = 1.5;

  SECTION("Four-atom chain (L = 2)") {
    // Non-planar chain 0-1-2-3 with bond lengths b = 1.5 and 90-degree angles
    // and dihedral. Only (0,1), (1,2), (2,3) are within r_bond = 1.35 * 1.5 =
    // 2.025, so block (0, 3) comes purely from the torsion 0-1-2-3.
    Eigen::VectorXd pos(12);
    pos << 0.0, b, 0.0, // atom 0
        0.0, 0.0, 0.0,  // atom 1 (j)
        b, 0.0, 0.0,    // atom 2 (k)
        b, 0.0, b;      // atom 3
    OpenBoxObjective objf(params, 12);

    const Eigen::MatrixXd H = eonc::pairhess::build(
        pos, "fischer", PotType::LJ, 1.0, 1.0, /*rcut_in=*/0.0, objf);

    Eigen::Vector3d g[4];
    REQUIRE(eonc::pairhess::torsionGrads(pos.segment<3>(0), pos.segment<3>(3),
                                         pos.segment<3>(6), pos.segment<3>(9),
                                         g));
    const double L = 2.0;
    const double rr = b * b;
    const double ktor_expected =
        0.0015 + 14.0 * std::pow(L, 0.57) / std::pow(rr, 4.0);
    // The bond-dependent term dominates the 0.0015 floor on a normal bond.
    REQUIRE(ktor_expected > 0.5);

    const Eigen::Matrix3d expected_03 =
        ktor_expected * (g[0] * g[3].transpose());
    const Eigen::Matrix3d got_03 = H.block<3, 3>(0, 9);
    REQUIRE((got_03 - expected_03).cwiseAbs().maxCoeff() < 1e-12);
  }

  SECTION("Branched central bond scales with L = |N(j)| + |N(k)| - 2") {
    // Add atom 4 bonded to atom 1 along -y (so |N(1)| = 3, |N(2)| = 2, L = 3).
    // d(0,4) = 2b = 3.0 > 2.025, d(4,2) = b*sqrt(2) > 2.025, d(4,3) = b*sqrt(3)
    // > 2.025. Block (0, 3) still comes solely from torsion 0-1-2-3.
    Eigen::VectorXd pos(15);
    pos << 0.0, b, 0.0, // atom 0
        0.0, 0.0, 0.0,  // atom 1 (j)
        b, 0.0, 0.0,    // atom 2 (k)
        b, 0.0, b,      // atom 3
        0.0, -b, 0.0;   // atom 4
    OpenBoxObjective objf(params, 15);

    const Eigen::MatrixXd H = eonc::pairhess::build(
        pos, "fischer", PotType::LJ, 1.0, 1.0, /*rcut_in=*/0.0, objf);

    Eigen::Vector3d g[4];
    REQUIRE(eonc::pairhess::torsionGrads(pos.segment<3>(0), pos.segment<3>(3),
                                         pos.segment<3>(6), pos.segment<3>(9),
                                         g));
    const double L = 3.0;
    const double rr = b * b;
    const double ktor_expected =
        0.0015 + 14.0 * std::pow(L, 0.57) / std::pow(rr, 4.0);
    const Eigen::Matrix3d expected_03 =
        ktor_expected * (g[0] * g[3].transpose());
    const Eigen::Matrix3d got_03 = H.block<3, 3>(0, 9);
    REQUIRE((got_03 - expected_03).cwiseAbs().maxCoeff() < 1e-12);
  }
}

} // namespace tests
