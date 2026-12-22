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
#include "eon/Hessian.h"
#include "eon/NudgedElasticBand.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

// Regression test: CI-NEB with XTB on a small (9-atom) molecule.
// Reproduces a bug where removing EIGEN_DEFAULT_TO_ROW_MAJOR silently changed
// the storage order of bare MatrixXd types, corrupting force projections and
// causing the NEB to diverge from the first step (issue introduced in
// 6e8461c3).
#ifdef _WIN32
TEST_CASE("CI-NEB XTB regression", "[neb][xtb]") {
  // MinGW xtb 6.7.1 does not converge the SCF on this band.
  // Catch2 exits 4 when every case in the binary is skipped.
  SUCCEED("MinGW xtb 6.7.1 does not converge the SCF on this band.");
}
#else
TEST_CASE("CI-NEB XTB regression", "[neb][xtb]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::XTB;
  ParametersLoadAccess::xtb_options(params).paramset = "GFN2xTB";
  ParametersLoadAccess::xtb_options(params).acc = 1.0;
  ParametersLoadAccess::xtb_options(params).elec_temperature = 300.0;
  ParametersLoadAccess::xtb_options(params).maxiter = 250;

  ParametersLoadAccess::neb_options(params).image_count = 10;
  ParametersLoadAccess::neb_options(params).spring.weighting.enabled = true;
  ParametersLoadAccess::neb_options(params).spring.weighting.k_min = 0.972;
  ParametersLoadAccess::neb_options(params).spring.weighting.k_max = 9.72;
  ParametersLoadAccess::neb_options(params).spring.weighting.trigger = 0.5;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::LINEAR;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::neb_options(params).climbing_image.enabled = true;
  ParametersLoadAccess::neb_options(params).climbing_image.converged_only =
      true;
  ParametersLoadAccess::neb_options(params).climbing_image.trigger_force = 0.5;
  ParametersLoadAccess::neb_options(params).climbing_image.trigger_factor = 0.8;
  ParametersLoadAccess::neb_options(params).force_tolerance = 0.0514221;
  ParametersLoadAccess::optimizer_options(params).method = OptType::LBFGS;
  ParametersLoadAccess::optimizer_options(params).max_iterations = 100;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.1;

  auto pot = eonc::helpers::sharePotential(eonc::helpers::makePotential(
      params.potential_options().potential, params));
  auto initial = std::make_shared<Matter>(pot, params);
  auto final_state = std::make_shared<Matter>(pot, params);

  std::string reactFile("reactant.con");
  std::string prodFile("product.con");
  initial->con2matter(reactFile);
  final_state->con2matter(prodFile);
  // 9-atom molecule in a 25 Å box. GFN2 has no PBC multipoles.
  initial->setPeriodic(false);
  final_state->setPeriodic(false);

  auto neb =
      std::make_unique<NudgedElasticBand>(initial, final_state, params, pot);
  auto status = neb->compute();

  REQUIRE(static_cast<int>(status) ==
          static_cast<int>(NudgedElasticBand::NEBStatus::GOOD));

  neb->findExtrema();
  REQUIRE(neb->numExtrema >= 1);
}

#ifdef WITH_RGSADDLE_DESCRIPTOR_BAND
namespace {

/// Where a converged band put its climbing image.
struct Climb {
  double energy;   // eV
  double residual; // norm of the force, eV/Angstrom
  double softest;  // smallest vibrational curvature, eV/Angstrom^2
  long descents;   // directions of negative curvature
};

Climb climb(const Parameters &params, const std::string &system,
            bool relaxEndpoints) {
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::XTB, params));
  auto endpoint = [&](const std::string &name) {
    auto matter = std::make_shared<Matter>(pot, params);
    matter->con2matter(system + name);
    matter->setPeriodic(false);
    if (relaxEndpoints) {
      REQUIRE(matter->relax(true));
    }
    return matter;
  };
  auto reactant = endpoint("reactant.con");
  auto product = endpoint("product.con");
  NudgedElasticBand neb(reactant, product, params, pot);
  REQUIRE(neb.compute() == NudgedElasticBand::NEBStatus::GOOD);
  REQUIRE(neb.climbingImage > 0);
  Matter &image = *neb.path[static_cast<size_t>(neb.climbingImage)];

  Climb found{};
  found.energy = image.getPotentialEnergy();
  found.residual = image.getForces().norm();
  const VectorXi all = VectorXi::LinSpaced(
      image.numberOfAtoms(), 0, static_cast<int>(image.numberOfAtoms()) - 1);
  Hessian hessian(params, &image);
  hessian.writeHessianFile(false);
  MatrixXd curvature = hessian.getHessian(&image, all);
  REQUIRE(curvature.rows() == 3 * image.numberOfAtoms());
  // eOn weights by the masses. The bound below needs the plain Hessian.
  for (Eigen::Index i = 0; i < curvature.rows(); ++i) {
    for (Eigen::Index j = 0; j < curvature.cols(); ++j) {
      curvature(i, j) *=
          std::sqrt(image.getMass(i / 3)) * std::sqrt(image.getMass(j / 3));
    }
  }
  const MatrixXd symmetric = 0.5 * (curvature + curvature.transpose());
  const VectorXd values =
      Eigen::SelfAdjointEigenSolver<MatrixXd>(symmetric).eigenvalues();
  // A bent free molecule has six rigid motions of zero curvature.
  VectorXd sizes = values.cwiseAbs();
  std::sort(sizes.data(), sizes.data() + sizes.size());
  found.softest = sizes(6);
  found.descents = (values.array() <= -found.softest).count();
  return found;
}

} // namespace

// A saddle point is a property of the surface and not of the distance the band
// measures. The Euclidean band is therefore an independent reference.
TEST_CASE("the descriptor band climbs to the saddle of the Euclidean band",
          "[neb][xtb][descriptor_band]") {
  // The isomerization of HCN to HNC, and the cycloaddition of N2O to ethylene.
  const auto [system, images, start, relaxEndpoints, weighted] =
      GENERATE(table<std::string, long, NEBInit, bool, bool>({
          {"hcn_", 8, NEBInit::SIDPP, true, true},
          {"", 10, NEBInit::LINEAR, false, false},
      }));
  CAPTURE(system);
  Parameters params;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::potential_options(params).potential = PotType::XTB;
  auto &xtb = ParametersLoadAccess::xtb_options(params);
  xtb.paramset = "GFN2xTB";
  xtb.acc = 1.0;
  xtb.elec_temperature = 300.0;
  xtb.maxiter = 250;
  auto &minimizer = ParametersLoadAccess::optimizer_options(params);
  minimizer.method = OptType::LBFGS;
  minimizer.max_iterations = 1000;
  minimizer.converged_force = 0.01;
  minimizer.max_move = 0.1;
  ParametersLoadAccess::hessian_options(params).fd_scheme = "central";
  auto &neb = ParametersLoadAccess::neb_options(params);
  neb.opt_method = OptType::LBFGS;
  neb.image_count = images;
  neb.max_iterations = 1000;
  neb.force_tolerance = 0.0514221;
  neb.initialization.method = start;
  neb.endpoints.minimize = false;
  neb.spring.weighting.enabled = weighted;
  neb.spring.weighting.k_min = 0.972;
  neb.spring.weighting.k_max = 9.72;
  neb.climbing_image.enabled = true;
  neb.climbing_image.converged_only = false;
  neb.climbing_image.trigger_force = 0.5;
  neb.climbing_image.trigger_factor = 0.8;

  const Climb euclidean = climb(params, system, relaxEndpoints);
  neb.soap.mode = "descriptor_riemannian";
  // The reactant's fragments are up to 4.6 Angstrom apart.
  neb.soap.cutoff = 6.0;
  const Climb descriptor = climb(params, system, relaxEndpoints);

  CAPTURE(euclidean.energy, descriptor.energy, euclidean.residual,
          descriptor.residual, euclidean.softest, descriptor.softest);
  CHECK(euclidean.descents == 1);
  CHECK(descriptor.descents == 1);
  // With force F and Hessian H the saddle lies F.H^-1.F/2 away in energy, at
  // most |F|^2 over twice the softest vibrational curvature. xtb stops its
  // self-consistency at 1e-6 Hartree for accuracy 1.
  const double softest = std::min(euclidean.softest, descriptor.softest);
  const double distance = (euclidean.residual * euclidean.residual +
                           descriptor.residual * descriptor.residual) /
                          (2.0 * softest);
  constexpr double scf = 1e-6 * 27.211386245988;
  CHECK(std::abs(euclidean.energy - descriptor.energy) <= distance + 2.0 * scf);
}
#endif
#endif

} /* namespace tests */
