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
#include "eon/NudgedElasticBand.h"
#include "eon/Potential.h"

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("rgsaddle CI-NEB reaches the LJ13 saddle and counts every call",
          "[neb][rgsaddle][force_calls][climbing_image]") {
  // lbfgs and fire band steps run in the rgsaddle session in this build;
  // cg stays on the host.
  const OptType method = GENERATE(OptType::LBFGS, OptType::FIRE, OptType::CG);
  CAPTURE(static_cast<int>(method));
  Parameters params;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  ParametersLoadAccess::neb_options(params).opt_method = method;
  ParametersLoadAccess::neb_options(params).image_count = 7;
  ParametersLoadAccess::neb_options(params).max_iterations = 1000;
  ParametersLoadAccess::neb_options(params).force_tolerance = 0.01;
  ParametersLoadAccess::neb_options(params).climbing_image.enabled = true;
  ParametersLoadAccess::neb_options(params).climbing_image.ocineb.use_mmf =
      false;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::LINEAR;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  ParametersLoadAccess::optimizer_options(params).max_move = 0.1;
  auto pot = std::make_shared<eonc::helpers::test::CountingPotential>(
      eonc::helpers::sharePotential(
          eonc::helpers::makePotential(PotType::LJ, params)));
  auto reactant = std::make_shared<Matter>(pot, params);
  auto product = std::make_shared<Matter>(pot, params);
  Matter saddle(pot, params);
  reactant->con2matter(std::string("reactant.con"));
  product->con2matter(std::string("product.con"));
  saddle.con2matter(std::string("saddle.con"));
  const double saddleEnergy = saddle.getPotentialEnergy();

  const size_t counterBefore = pot->forceCallCounter;
  const size_t kernelBefore = pot->kernelCalls;
  NudgedElasticBand neb(reactant, product, params, pot);
  const auto status = neb.compute();
  const size_t counted = pot->forceCallCounter - counterBefore;
  const size_t kernel = pot->kernelCalls - kernelBefore;
  CAPTURE(counted, kernel, neb.lastIteration(), saddleEnergy);
  REQUIRE(status == NudgedElasticBand::NEBStatus::GOOD);
  REQUIRE(kernel > 0);
  REQUIRE(counted == kernel);
  REQUIRE(neb.climbingImage > 0);
  REQUIRE(
      neb.path[static_cast<size_t>(neb.climbingImage)]->getPotentialEnergy() ==
      Catch::Approx(saddleEnergy).margin(1e-2));
}

namespace {

struct BandOption {
  std::string name;
  std::function<void(neb_options_t &)> set;
};

/// Atom 0 free, fixed at one place in every image, fixed at another place in
/// the product, or fixed on the z axis only.
enum class Anchor { None, SharedPlace, OwnPlace, OneAxis };

} // namespace

TEST_CASE("a stepped band carries the force the client projects",
          "[neb][rgsaddle][projection]") {
  // The run converges on projectedForce. Whichever optimizer steps the band,
  // that force is the one updateForces() forms from the same images, so a
  // build with rgsaddle converges on the band a build without it does.
  const auto option = GENERATE(values<BandOption>({
      {"defaults", [](neb_options_t &) {}},
      {"energy_weighted",
       [](neb_options_t &neb) {
         neb.spring.weighting.enabled = true;
         neb.spring.weighting.trigger = 0.0;
       }},
      {"onsager_machlup",
       [](neb_options_t &neb) { neb.spring.om.enabled = true; }},
      {"onsager_machlup, om_optimize_k = false",
       [](neb_options_t &neb) {
         neb.spring.om.enabled = true;
         neb.spring.om.optimize_k = false;
       }},
      {"old_tangent",
       [](neb_options_t &neb) { neb.climbing_image.use_old_tangent = true; }},
      {"doubly_nudged",
       [](neb_options_t &neb) { neb.spring.doubly_nudged = true; }},
      {"doubly_nudged_switching",
       [](neb_options_t &neb) {
         neb.spring.doubly_nudged = true;
         neb.spring.use_switching = true;
       }},
      {"elastic_band",
       [](neb_options_t &neb) { neb.spring.use_elastic_band = true; }},
      {"geometric_spring",
       [](neb_options_t &neb) { neb.spring.geometric = true; }},
  }));
  const OptType method = GENERATE(OptType::LBFGS, OptType::FIRE);
  const bool climbing = GENERATE(false, true);
  const Anchor anchor = GENERATE(Anchor::None, Anchor::SharedPlace,
                                 Anchor::OwnPlace, Anchor::OneAxis);
  CAPTURE(option.name, static_cast<int>(method), climbing,
          static_cast<int>(anchor));

  Parameters params;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto &options = ParametersLoadAccess::neb_options(params);
  options.opt_method = method;
  options.image_count = 5;
  options.max_iterations = 4;
  options.force_tolerance = 1e-12;
  options.climbing_image.enabled = climbing;
  options.climbing_image.ocineb.use_mmf = false;
  options.initialization.method = NEBInit::LINEAR;
  options.endpoints.minimize = false;
  option.set(options);
  ParametersLoadAccess::optimizer_options(params).max_move = 0.05;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  auto reactant = std::make_shared<Matter>(pot, params);
  auto product = std::make_shared<Matter>(pot, params);
  reactant->con2matter(std::string("reactant.con"));
  product->con2matter(std::string("product.con"));
  if (anchor != Anchor::None) {
    AtomMatrix ends = product->getPositions();
    ends.rowwise() += reactant->getPositions().row(0) - ends.row(0);
    if (anchor == Anchor::OwnPlace) {
      ends(0, 0) += 0.1;
    }
    product->setPositions(ends);
    const bool held = anchor != Anchor::OneAxis;
    reactant->setFixedMask(0, {held, held, true});
    product->setFixedMask(0, {held, held, true});
  }

  NudgedElasticBand neb(reactant, product, params, pot);
  static_cast<void>(neb.compute());
  REQUIRE(neb.lastIteration() == 4);
  std::vector<AtomMatrix> stepped;
  for (long i = 1; i <= neb.numImages; ++i) {
    stepped.push_back(*neb.projectedForce[static_cast<size_t>(i)]);
  }
  const auto climber = neb.climbingImage;
  neb.updateForces();
  REQUIRE(neb.climbingImage == climber);
  for (long i = 1; i <= neb.numImages; ++i) {
    CAPTURE(i);
    // Both sides are a few dot products over 3N = 39 terms, each within
    // 39 * 1.1e-16 of the force norm.
    const double bound =
        1e-12 * (1.0 + neb.path[static_cast<size_t>(i)]->getForces().norm());
    REQUIRE((stepped[static_cast<size_t>(i - 1)] -
             *neb.projectedForce[static_cast<size_t>(i)])
                .cwiseAbs()
                .maxCoeff() <= bound);
  }
}

} // namespace tests
