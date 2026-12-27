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
// Solid-state bands of rgpot's periodic pair kernels in cells narrower than
// twice the cutoff. The kernels sum every image inside the cutoff, so the
// force and the stress stay derivatives of the energy there and equal those of
// the same crystal in a wide cell.
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/NudgedElasticBand.h"
#include "eon/potentials/RgpotAdapter/RgpotAdapter.h"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"

#include <cmath>
#include <cstdio>
#include <memory>

namespace tests {
namespace {

static eonc::helpers::test::QuillTestLogger quillSetup;

// n x n x n conventional fcc cells of argon in the cell `cell`, placed at
// fixed fractional coordinates.
void fillFcc(eonc::Matter &matter, int n, const Matrix3d &cell) {
  const double basis[4][3] = {
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  const long count = 4L * n * n * n;
  matter.resize(count);
  AtomMatrix fractional(count, 3);
  long atom = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      for (int k = 0; k < n; ++k) {
        for (const auto &site : basis) {
          fractional(atom, 0) = (site[0] + i) / n;
          fractional(atom, 1) = (site[1] + j) / n;
          fractional(atom, 2) = (site[2] + k) / n;
          matter.setAtomicNr(atom, 18);
          matter.setMass(atom, 39.948);
          ++atom;
        }
      }
    }
  }
  matter.setCell(cell);
  matter.setPeriodic(true);
  matter.setPositions(fractional * cell);
}

struct Band {
  Parameters params;
  std::shared_ptr<RgpotAdapter<rgpot::LJPot>> pot;
  std::shared_ptr<eonc::Matter> reactant;
  std::shared_ptr<eonc::Matter> product;

  // Reactant: cubic cell of side n a. Product: the cell stretched by 4 % in
  // x and y and compressed to match in z, at fixed fractional coordinates.
  Band(eonc::OptType method, int n, double lattice, double cutoff) {
    ParametersLoadAccess::main_options(params).parallel = false;
    auto &neb = ParametersLoadAccess::neb_options(params);
    neb.image_count = 5;
    neb.max_iterations = 2000;
    neb.opt_method = method;
    neb.force_tolerance = 1e-3;
    neb.solid_state.enabled = true;
    neb.climbing_image.enabled = true;
    neb.climbing_image.trigger_force = 0.5;
    auto &opt = ParametersLoadAccess::optimizer_options(params);
    opt.method = method;
    opt.max_move = 0.05;
    opt.max_iterations = 2000;
    opt.converged_force = neb.force_tolerance;

    pot = std::make_shared<RgpotAdapter<rgpot::LJPot>>(
        eonc::PotType::LJ, params, rgpot::LJConfig{.cutoff = cutoff});
    reactant = std::make_shared<eonc::Matter>(pot, params);
    product = std::make_shared<eonc::Matter>(pot, params);
    const double side = n * lattice;
    const double stretch = 1.04;
    Matrix3d h0 = Matrix3d::Zero();
    Matrix3d h1 = Matrix3d::Zero();
    h0.diagonal() << side, side, side;
    h1.diagonal() << side * stretch, side * stretch, side / (stretch * stretch);
    fillFcc(*reactant, n, h0);
    fillFcc(*product, n, h1);
  }

  std::unique_ptr<eonc::NudgedElasticBand> neb() const {
    return std::make_unique<eonc::NudgedElasticBand>(reactant, product, params,
                                                     pot);
  }
};

// Central differences of the energy against the force and the Cauchy stress
// sigma = (1/V) dE/deps of a cell with two atoms about half an edge apart.
template <class Pot>
void requireEnergyDerivatives(Pot &pot, int atomicNumber, const Matrix3d &h,
                              double step) {
  AtomMatrix x = AtomMatrix::Zero(2, 3);
  x.row(1) =
      0.48 * h.row(0) + Eigen::RowVector3d(0.0, 0.05, -0.03) * h.trace() / 3.0;
  VectorXi z(2);
  z << atomicNumber, atomicNumber;
  const auto energy = [&](const AtomMatrix &at, const Matrix3d &cell) {
    return std::get<0>(pot.get_ef(at, z, cell));
  };
  const AtomMatrix force = std::get<1>(pot.get_ef(x, z, h));
  const Matrix3d stress = pot.cauchyStress();
  REQUIRE(force.norm() > 1e-3);
  REQUIRE(stress.norm() > 1e-4);
  for (int atom = 0; atom < 2; ++atom) {
    for (int axis = 0; axis < 3; ++axis) {
      CAPTURE(atom, axis);
      AtomMatrix up = x;
      AtomMatrix down = x;
      up(atom, axis) += step;
      down(atom, axis) -= step;
      REQUIRE_THAT(-(energy(up, h) - energy(down, h)) / (2.0 * step),
                   Catch::Matchers::WithinAbs(force(atom, axis),
                                              1e-6 * (1.0 + force.norm())));
    }
  }
  const double volume = std::abs(h.determinant());
  for (int row = 0; row < 3; ++row) {
    for (int col = 0; col < 3; ++col) {
      CAPTURE(row, col);
      Matrix3d eps = Matrix3d::Zero();
      eps(row, col) = step;
      const Matrix3d grow = Matrix3d::Identity() + eps;
      const Matrix3d shrink = Matrix3d::Identity() - eps;
      REQUIRE_THAT(
          (energy(x * grow, h * grow) - energy(x * shrink, h * shrink)) /
              (2.0 * step * volume),
          Catch::Matchers::WithinAbs(stress(row, col),
                                     1e-6 * (1.0 + stress.norm())));
    }
  }
}

TEST_CASE("force and stress are energy derivatives in a cell narrower than "
          "twice the cutoff",
          "[neb][solid_state]") {
  Parameters params;
  Matrix3d tilted;
  tilted << 1.0, 0.0, 0.0, 0.31, 1.07, 0.0, -0.22, 0.18, 1.15;
  Matrix3d box = Matrix3d::Zero();
  box.diagonal() << 1.0, 1.05, 1.1;

  RgpotAdapter<rgpot::LJPot> lj(eonc::PotType::LJ, params,
                                rgpot::LJConfig{.cutoff = 2.5});
  RgpotAdapter<rgpot::MorsePot> morse(eonc::PotType::MORSE_PT, params,
                                      rgpot::MorseConfig{});
  // Edges below the cutoff, between the cutoff and twice the cutoff, and
  // exactly twice the cutoff.
  for (const double edge : {1.3, 3.1, 5.0}) {
    CAPTURE(edge);
    requireEnergyDerivatives(lj, 18, edge * box, 1e-5);
    requireEnergyDerivatives(lj, 18, edge * tilted, 1e-5);
  }
  for (const double edge : {2.8, 5.5}) {
    CAPTURE(edge);
    requireEnergyDerivatives(morse, 78, edge * box, 1e-4);
    requireEnergyDerivatives(morse, 78, edge * tilted, 1e-4);
  }
}

TEST_CASE("Two images sharing a potential retain their own stress evaluation",
          "[neb][solid_state][parallel]") {
  Band band(eonc::OptType::FIRE, 2, 1.6, 1.4);
  ParametersLoadAccess::main_options(band.params).parallel = true;
  band.reactant->getPotentialEnergy();
  const Matrix3d reactant = band.pot->cauchyStress();
  band.product->getPotentialEnergy();
  const Matrix3d product = band.pot->cauchyStress();
  REQUIRE_FALSE(reactant.isApprox(product));
  const auto calls = band.pot->forceCallCounter.load();
  REQUIRE(band.reactant->cauchyStress().isApprox(reactant));
  REQUIRE(band.product->cauchyStress().isApprox(product));
  REQUIRE(band.pot->forceCallCounter.load() == calls);
}

// The energy per atom, the largest force and the Cauchy stress of `image`
// repeated n x n x n times.
struct Repeated {
  double energy;
  double force;
  Matrix3d stress;
};
Repeated repeated(RgpotAdapter<rgpot::LJPot> &pot, const eonc::Matter &image,
                  int n) {
  const Matrix3d cell = image.getCell();
  const AtomMatrix x = image.getPositions();
  AtomMatrix all(x.rows() * n * n * n, 3);
  long atom = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      for (int k = 0; k < n; ++k) {
        all.middleRows(atom, x.rows()) =
            x.rowwise() + Eigen::RowVector3d(i, j, k) * cell;
        atom += x.rows();
      }
    }
  }
  const VectorXi z = VectorXi::Constant(all.rows(), image.getAtomicNr(0));
  const auto [energy, force] = pot.get_ef(all, z, n * cell);
  return {energy / static_cast<double>(all.rows()), force.cwiseAbs().maxCoeff(),
          pot.cauchyStress()};
}

TEST_CASE("the solid-state band converges with FIRE and with L-BFGS in a "
          "cell narrower than twice the cutoff, on images of the wide cell",
          "[neb][solid_state][fire]") {
  for (const auto method : {eonc::OptType::FIRE, eonc::OptType::LBFGS}) {
    const char *name = method == eonc::OptType::FIRE ? "FIRE" : "LBFGS";
    // Cells 1.6 and 3.2 wide with a cutoff of 1.4.
    for (const int n : {1, 2}) {
      CAPTURE(name, n);
      Band setup(method, n, 1.6, 1.4);
      auto band = setup.neb();
      const auto status = band->compute();
      const double force = band->convergenceForce();
      std::printf("%s solid-state band n %d: status %d iterations %ld max "
                  "force %.3e\n",
                  name, n, static_cast<int>(status), band->lastIteration(),
                  force);
      REQUIRE(status == eonc::NudgedElasticBand::NEBStatus::GOOD);
      REQUIRE(band->lastIteration() > 0);
      REQUIRE(force < 1e-3);
      if (n > 1) {
        continue;
      }
      for (const auto &image : band->path) {
        const double energy = image->getPotentialEnergy() / 4.0;
        const double largest = image->getForces().cwiseAbs().maxCoeff();
        const Matrix3d stress = image->cauchyStress();
        const Repeated wide = repeated(*setup.pot, *image, 3);
        REQUIRE_THAT(wide.energy, Catch::Matchers::WithinAbs(energy, 1e-10));
        REQUIRE_THAT(wide.force, Catch::Matchers::WithinAbs(largest, 1e-9));
        REQUIRE((wide.stress - stress).cwiseAbs().maxCoeff() < 1e-9);
      }
    }
  }
}

} // namespace
} // namespace tests
