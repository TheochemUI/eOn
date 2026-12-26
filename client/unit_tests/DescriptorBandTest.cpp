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

/// The band whose tangents and springs live in descriptor space
/// ([SOAP NEB] soap_neb_mode = descriptor_riemannian).

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/NudgedElasticBand.h"
#include "eon/ParametersJSON.h"
#include "eon/Potential.h"
#ifdef WITH_RGSADDLE_DESCRIPTOR_BAND
#include "eon/DescriptorBand.h"
#endif

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

using Catch::Matchers::ContainsSubstring;
using eonc::helpers::test::CountingPotential;

/// The two LJ13 minima of neb_lj13, joined by one first-order saddle that
/// saddle.con holds. The descriptor band is on, the climbing image is off.
struct LJ13Band {
  Parameters params;
  std::shared_ptr<Potential> pot;
  std::shared_ptr<Matter> reactant;
  std::shared_ptr<Matter> product;

  LJ13Band() {
    ParametersLoadAccess::main_options(params).parallel = false;
    ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
    auto &neb = ParametersLoadAccess::neb_options(params);
    neb.opt_method = OptType::LBFGS;
    neb.image_count = 5;
    neb.max_iterations = 4;
    neb.force_tolerance = 1e-12;
    neb.climbing_image.enabled = false;
    neb.climbing_image.ocineb.use_mmf = false;
    neb.initialization.method = NEBInit::LINEAR;
    neb.endpoints.minimize = false;
    neb.soap.mode = "descriptor_riemannian";
    pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, params));
  }

  neb_options_t &options() { return ParametersLoadAccess::neb_options(params); }

  /// Reads the endpoints on the current potential.
  void load() {
    reactant = std::make_shared<Matter>(pot, params);
    product = std::make_shared<Matter>(pot, params);
    reactant->con2matter(std::string("reactant.con"));
    product->con2matter(std::string("product.con"));
  }

  std::unique_ptr<NudgedElasticBand> neb() {
    if (!reactant) {
      load();
    }
    return std::make_unique<NudgedElasticBand>(reactant, product, params, pot);
  }
};

} // namespace

TEST_CASE("[SOAP NEB] is off by default and keeps its values in INI and JSON",
          "[params][neb][descriptor_band]") {
  Parameters defaults;
  REQUIRE(defaults.neb_options().soap.mode == "euclidean");
  Parameters ini;
  // The keys are the ones the rgconf schema gives this section.
  REQUIRE(ini.load_ini_text("[SOAP NEB]\n"
                            "soap_neb_mode = descriptor_riemannian\n"
                            "tikhonov_lambda = 0.02\n"
                            "project_tangent_to_manifold = false\n"
                            "geodesic_descriptor_init = true\n"
                            "max_move = 0.07\n"
                            "cutoff_radius = 6.0\n"
                            "smoothing_width = 0.4\n"
                            "density_width = 0.25\n"
                            "max_radial = 5\n"
                            "max_angular = 3\n") == 0);
  Parameters json;
  eonc::config::from_json(eonc::config::to_json(ini), json);
  for (const Parameters *p : {&ini, &json}) {
    const auto &soap = p->neb_options().soap;
    CHECK(soap.mode == "descriptor_riemannian");
    CHECK(soap.damping == 0.02);
    CHECK_FALSE(soap.project_tangent);
    CHECK(soap.geodesic_init);
    CHECK(soap.max_move == 0.07);
    CHECK(soap.cutoff == 6.0);
    CHECK(soap.smoothing_width == 0.4);
    CHECK(soap.density_width == 0.25);
    CHECK(soap.max_radial == 5);
    CHECK(soap.max_angular == 3);
  }
}

TEST_CASE("the descriptor band names every option it cannot take",
          "[neb][descriptor_band]") {
  using Change = std::function<void(LJ13Band &)>;
  const std::vector<std::pair<std::string, Change>> refused = {
      {"soap_neb_mode is euclidean or descriptor_riemannian, not 'cosine'",
       [](LJ13Band &b) { b.options().soap.mode = "cosine"; }},
      {"opt_method lbfgs, fire or xtsci",
       [](LJ13Band &b) { b.options().opt_method = OptType::CG; }},
      {"elastic_band",
       [](LJ13Band &b) { b.options().spring.use_elastic_band = true; }},
      {"doubly_nudged",
       [](LJ13Band &b) { b.options().spring.doubly_nudged = true; }},
      {"onsager_machlup",
       [](LJ13Band &b) { b.options().spring.om.enabled = true; }},
      {"geometric_spring",
       [](LJ13Band &b) { b.options().spring.geometric = true; }},
      {"old_tangent",
       [](LJ13Band &b) { b.options().climbing_image.use_old_tangent = true; }},
      {"band_precon", [](LJ13Band &b) { b.options().band.precon = "exp"; }},
      {"band_stepper",
       [](LJ13Band &b) { b.options().band.stepper = "ode12r"; }},
      {"ci_mmf",
       [](LJ13Band &b) { b.options().climbing_image.ocineb.use_mmf = true; }},
      {"zoom_neb", [](LJ13Band &b) { b.options().zoom.enabled = true; }},
      {"converged_force",
       [](LJ13Band &b) { b.options().force_tolerance = 0.0; }},
      {"tikhonov_lambda", [](LJ13Band &b) { b.options().soap.damping = -1.0; }},
      {"max_move", [](LJ13Band &b) { b.options().soap.max_move = 0.0; }},
      {"cutoff_radius", [](LJ13Band &b) { b.options().soap.cutoff = 0.0; }},
      {"density_width",
       [](LJ13Band &b) { b.options().soap.density_width = 0.0; }},
      {"max_radial", [](LJ13Band &b) { b.options().soap.max_radial = 0; }},
      {"max_angular", [](LJ13Band &b) { b.options().soap.max_angular = -1; }},
      {"smoothing_width",
       [](LJ13Band &b) { b.options().soap.smoothing_width = 0.4; }},
      {"project_tangent_to_manifold",
       [](LJ13Band &b) { b.options().soap.project_tangent = false; }},
      {"geodesic_descriptor_init",
       [](LJ13Band &b) { b.options().soap.geodesic_init = true; }},
      {"all three axes or on none",
       [](LJ13Band &b) {
         b.load();
         for (auto &end : {b.reactant, b.product}) {
           end->setFixedMask(2, {true, false, false});
         }
       }},
  };
  for (const auto &[named, change] : refused) {
    CAPTURE(named);
    LJ13Band band;
    change(band);
    CHECK_THROWS_WITH(band.neb(), ContainsSubstring("[SOAP NEB]") &&
                                      ContainsSubstring(named));
  }
}

#ifndef WITH_RGSADDLE_DESCRIPTOR_BAND
TEST_CASE("the descriptor band asks for the library that has it",
          "[neb][descriptor_band]") {
  REQUIRE_THROWS_WITH(LJ13Band().neb(),
                      ContainsSubstring("rgsaddle 2.0.0 or newer"));
}
#else

TEST_CASE("the reported component bounds every convergence metric",
          "[neb][descriptor_band]") {
  using eonc::DescriptorBand;
  // Attained when every component of the force is one.
  const AtomMatrix ones = AtomMatrix::Ones(7, 3);
  CHECK(DescriptorBand::metricBound("norm", 7) ==
        Catch::Approx(ones.norm()).epsilon(1e-15));
  CHECK(DescriptorBand::metricBound("max_atom", 7) ==
        Catch::Approx(ones.rowwise().norm().maxCoeff()).epsilon(1e-15));
  CHECK(DescriptorBand::metricBound("max_component", 7) == 1.0);
  CHECK_THROWS_AS(DescriptorBand::metricBound("rms", 7), std::invalid_argument);
}

// A saddle point is a property of the potential and not of the metric the
// band measures distance with, so saddle.con is an independent reference for
// every setting below.
TEST_CASE("the descriptor CI band reaches the LJ13 saddle",
          "[neb][descriptor_band][climbing_image][force_calls]") {
  const auto [method, damping, weighted] =
      GENERATE(table<OptType, double, bool>({
          {OptType::LBFGS, 0.01, false},
          {OptType::LBFGS, 0.01, true},
          {OptType::LBFGS, 0.0, false},
          {OptType::FIRE, 0.01, false},
      }));
  CAPTURE(static_cast<int>(method), damping, weighted);
  LJ13Band band;
  auto counting = std::make_shared<CountingPotential>(band.pot);
  band.pot = counting;
  auto &options = band.options();
  options.opt_method = method;
  options.image_count = 7;
  options.max_iterations = 1000;
  options.force_tolerance = 0.01;
  options.climbing_image.enabled = true;
  options.spring.weighting.enabled = weighted;
  options.soap.damping = damping;
  Matter saddle(band.pot, band.params);
  saddle.con2matter(std::string("saddle.con"));
  const double saddleEnergy = saddle.getPotentialEnergy();
  band.load();

  const size_t counterBefore = counting->forceCallCounter;
  const size_t kernelBefore = counting->kernelCalls;
  auto neb = band.neb();
  const auto status = neb->compute();
  const size_t counted = counting->forceCallCounter - counterBefore;
  const size_t kernel = counting->kernelCalls - kernelBefore;
  CAPTURE(counted, neb->lastIteration(), saddleEnergy, neb->convergenceForce());
  REQUIRE(status == NudgedElasticBand::NEBStatus::GOOD);
  REQUIRE(neb->convergenceForce() < options.force_tolerance);
  REQUIRE(counted == kernel);
  REQUIRE(neb->climbingImage > 0);
  CHECK(neb->path[static_cast<size_t>(neb->climbingImage)]
            ->getPotentialEnergy() == Catch::Approx(saddleEnergy).margin(1e-2));
}

TEST_CASE("a descriptor band that armed its climbing image late climbs before "
          "it converges",
          "[neb][descriptor_band][climbing_image]") {
  LJ13Band band;
  auto &options = band.options();
  options.image_count = 7;
  options.max_iterations = 1000;
  options.force_tolerance = 0.05;
  options.climbing_image.enabled = true;
  // The trigger is the tolerance: the band that first meets the one meets
  // the other, and its projection did not climb.
  options.climbing_image.trigger_force = 0.05;
  options.climbing_image.trigger_factor = 0.0;
  Matter saddle(band.pot, band.params);
  saddle.con2matter(std::string("saddle.con"));
  auto neb = band.neb();
  REQUIRE(neb->compute() == NudgedElasticBand::NEBStatus::GOOD);
  REQUIRE(neb->climbingImage > 0);
  CHECK(neb->path[static_cast<size_t>(neb->climbingImage)]
            ->getPotentialEnergy() ==
        Catch::Approx(saddle.getPotentialEnergy()).margin(1e-2));
}

TEST_CASE("the descriptor band evaluates each image once per step",
          "[neb][descriptor_band][force_calls]") {
  const long images = GENERATE(1, 2, 5);
  CAPTURE(images);
  LJ13Band band;
  auto counting = std::make_shared<CountingPotential>(band.pot);
  band.pot = counting;
  band.options().image_count = images;
  // FIRE 2.0 goes back half a step and evaluates again after a step against
  // the force, which these steps are too short for.
  band.options().opt_method = OptType::FIRE;
  band.options().soap.max_move = 1e-3;
  band.load();
  const size_t before = counting->kernelCalls;
  auto neb = band.neb();
  REQUIRE(neb->compute() == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS);
  // The first iteration measures the initial path and the last one stops.
  const long steps = band.options().max_iterations - 1;
  // Two endpoints, the interior of the initial path, the interior per step.
  CHECK(counting->kernelCalls - before ==
        static_cast<size_t>(2 + images * (1 + steps)));
}

TEST_CASE("the descriptor band puts every row on its own image",
          "[neb][descriptor_band]") {
  // With two interior images the endpoint request and the interior request
  // have the same number of rows.
  const long images = GENERATE(2, 5);
  const bool parallel = GENERATE(false, true);
  CAPTURE(images, parallel);
  using eonc::helpers::test::PerImageLJ;
  LJ13Band band;
  ParametersLoadAccess::main_options(band.params).parallel = parallel;
  band.pot =
      std::make_shared<PerImageLJ>(std::make_shared<PerImageLJ::Threads>());
  band.options().image_count = images;
  band.options().soap.max_move = 0.01;
  auto neb = band.neb();
  std::vector<AtomMatrix> before;
  for (const auto &image : neb->path) {
    before.push_back(image->getPositions());
  }
  auto apart = [](const AtomMatrix &a, const AtomMatrix &b) {
    return (a - b).rowwise().norm().maxCoeff();
  };
  static_cast<void>(neb->compute());
  Matter probe(*band.reactant);
  // The image and the probe add the same 78 pair terms in the order of their
  // own neighbour lists. No term lies below the 1 eV well, so the magnitudes
  // add up to |E| + 2 * 78 eV at most, and either order is within 78 unit
  // roundoffs of that sum from the exact energy.
  auto rounding = [](double energy) {
    return 78.0 * std::numeric_limits<double>::epsilon() *
           (std::abs(energy) + 2.0 * 78.0);
  };
  // An image that received its neighbour's row would have moved further than
  // the steps allow.
  const double cap = band.options().soap.max_move *
                     static_cast<double>(band.options().max_iterations - 1);
  for (size_t i = 0; i + 1 < before.size(); ++i) {
    REQUIRE(apart(before[i], before[i + 1]) > 2.0 * cap);
  }
  for (size_t i = 0; i < before.size(); ++i) {
    CAPTURE(i);
    Matter &image = *neb->path[i];
    const double moved = apart(image.getPositions(), before[i]);
    if (i == 0 || i + 1 == before.size()) {
      CHECK(moved == 0.0);
    } else {
      CHECK(moved > 0.0);
      CHECK(moved <= cap * (1.0 + 1e-9));
    }
    probe.setPositions(image.getPositions());
    const double energy = probe.getPotentialEnergy();
    CHECK(std::abs(image.getPotentialEnergy() - energy) <= rounding(energy));
    // The forces round in the same way. A neighbour's forces are off by more
    // than a thousandth, which the bound is far below.
    const AtomMatrix forces = probe.getForces();
    CHECK((image.getForces() - forces).cwiseAbs().maxCoeff() <= 1e-9);
    const size_t next = i + 1 < before.size() ? i + 1 : i - 1;
    CHECK((neb->path[next]->getForces() - forces).cwiseAbs().maxCoeff() > 1e-3);
  }
}

TEST_CASE("fixed atoms stay where the descriptor band found them",
          "[neb][descriptor_band]") {
  LJ13Band band;
  band.load();
  for (auto &end : {band.reactant, band.product}) {
    end->setFixed(0, 1);
    end->setFixed(7, 1);
  }
  auto neb = band.neb();
  std::vector<AtomMatrix> before;
  for (const auto &image : neb->path) {
    before.push_back(image->getPositions());
  }
  static_cast<void>(neb->compute());
  for (size_t i = 1; i + 1 < before.size(); ++i) {
    const AtomMatrix &after = neb->path[i]->getPositions();
    CHECK(after.row(0) == before[i].row(0));
    CHECK(after.row(7) == before[i].row(7));
    CHECK(after.row(3) != before[i].row(3));
  }
}

TEST_CASE("a periodic descriptor band may cross the cell boundary",
          "[neb][descriptor_band][pbc]") {
  // The same cluster in the middle of its cell and astride one face. Matter
  // wraps an atom that crosses the face and the session keeps the band whole.
  // A session that was opened again on a wrap would lose its L-BFGS pairs and
  // leave the first path.
  struct Path {
    std::vector<AtomMatrix> start;
    std::vector<AtomMatrix> end;
    std::vector<double> energies;
  };
  auto run = [](double shift) {
    LJ13Band band;
    band.options().max_iterations = 12;
    band.load();
    for (auto &end : {band.reactant, band.product}) {
      AtomMatrix p = end->getPositions();
      p.col(0).array() += shift;
      end->setPositions(p);
    }
    auto neb = band.neb();
    Path path;
    for (const auto &image : neb->path) {
      path.start.push_back(image->getPositions());
    }
    static_cast<void>(neb->compute());
    for (const auto &image : neb->path) {
      path.end.push_back(image->getPositions());
      path.energies.push_back(image->getPotentialEnergy());
    }
    return path;
  };
  LJ13Band cell;
  cell.load();
  REQUIRE(cell.reactant->getPeriodic());
  const double edge = cell.reactant->getCell()(0, 0);
  const Path middle = run(0.0);
  // Put the face halfway along the longest x displacement of that run.
  size_t image = 1;
  Eigen::Index atom = 0;
  double longest = 0.0;
  for (size_t i = 1; i + 1 < middle.end.size(); ++i) {
    Eigen::Index row = 0;
    const double dx =
        (middle.end[i] - middle.start[i]).col(0).cwiseAbs().maxCoeff(&row);
    if (dx > longest) {
      longest = dx;
      image = i;
      atom = row;
    }
  }
  const double halfway =
      0.5 * (middle.start[image](atom, 0) + middle.end[image](atom, 0));
  const Path astride = run(edge - halfway);
  REQUIRE(std::abs(astride.end[image](atom, 0) -
                   astride.start[image](atom, 0)) > 0.5 * edge);
  for (size_t i = 0; i < middle.energies.size(); ++i) {
    CAPTURE(i);
    CHECK(astride.energies[i] ==
          Catch::Approx(middle.energies[i]).margin(1e-6));
  }
}

TEST_CASE("a negative cell edge leaves the rgsaddle bands as they are",
          "[neb][descriptor_band][pbc][cell]") {
  const std::string mode = GENERATE("euclidean", "descriptor_riemannian");
  CAPTURE(mode);
  auto run = [&](double sign) {
    LJ13Band band;
    band.options().soap.mode = mode;
    band.options().max_iterations = 12;
    band.load();
    for (auto &end : {band.reactant, band.product}) {
      Matrix3d cell = end->getCell();
      cell.row(0) *= sign;
      // The first atom sits on the x face.
      AtomMatrix p = end->getPositions();
      p.col(0).array() -= band.product->getPosition(0, 0) + 0.01;
      end->setCell(cell);
      end->setPositions(p);
    }
    auto neb = band.neb();
    static_cast<void>(neb->compute());
    std::vector<double> energies;
    for (const auto &image : neb->path) {
      energies.push_back(image->getPotentialEnergy());
      CHECK(image->getCell()(0, 0) * sign > 0.0);
    }
    return energies;
  };
  const auto expected = run(1.0);
  const auto turned = run(-1.0);
  for (size_t i = 0; i < expected.size(); ++i) {
    CAPTURE(i);
    CHECK(turned[i] == Catch::Approx(expected[i]).margin(1e-6));
  }
}

TEST_CASE("the descriptor band follows a path that its host moved",
          "[neb][descriptor_band]") {
  LJ13Band band;
  auto &soap = band.options().soap;
  soap.max_move = 1e-6;
  auto neb = band.neb();
  neb->updateForces();
  eonc::DescriptorBand session(*neb, band.params);
  session.step(0.0);
  AtomMatrix moved = neb->path[2]->getPositions();
  moved(4, 1) += 0.1;
  neb->path[2]->setPositions(moved);
  session.step(0.0);
  // The step is capped at 1e-6, and adding it rounds each coordinate.
  const double rounding = 8.0 * std::numeric_limits<double>::epsilon() *
                          moved.cwiseAbs().maxCoeff();
  CHECK((neb->path[2]->getPositions() - moved).rowwise().norm().maxCoeff() <=
        1e-6 + rounding);
}

namespace {
struct Cancelled final : std::runtime_error {
  using std::runtime_error::runtime_error;
};
} // namespace

TEST_CASE("an error of the potential leaves the descriptor band as it was "
          "thrown",
          "[neb][descriptor_band]") {
  using eonc::helpers::test::PerImageLJ;
  LJ13Band band;
  auto calls = std::make_shared<int>(0);
  // The endpoints and the initial path take seven calls.
  band.pot = std::make_shared<PerImageLJ>(
      std::make_shared<PerImageLJ::Threads>(), [calls]() {
        if (++*calls > 9) {
          throw Cancelled("stopped by the host");
        }
      });
  auto neb = band.neb();
  CHECK_THROWS_MATCHES(neb->compute(), Cancelled,
                       Catch::Matchers::Message("stopped by the host"));
}

#endif

} // namespace tests
