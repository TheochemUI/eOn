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

/// potential = gpr: what [GPRPot] hands to rgpot::GPRPot, and a band whose
/// images share one model. tests/test_gpr_potential.py fits a model through
/// libgpridge and checks its energies and forces.

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Matter.h"
#include "eon/NudgedElasticBand.h"
#include "eon/potentials/RgpotAdapter/RgpotAdapter.h"
#include "rgpot/LennardJones/LJPot.hpp"

#if defined(__has_include) && __has_include("rgpot/GPRPot/GPRPot.hpp")
#include "rgpot/GPRPot/GPRPot.hpp"
#define EON_TEST_HAS_GPRPOT
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

/// Harmonic springs between all pairs of atoms, with the capabilities of
/// GPRPot: one thread at a time, and a band in one call. Shared is what
/// ImagesShareKernel answers for it.
template <bool Shared> class SpringKernel {
public:
  struct Config {
    double stiffness{2.0};
    double length{1.1};
  };
  inline static std::size_t constructed{0};
  inline static std::vector<std::size_t> batches{};

  explicit SpringKernel(const Config &config)
      : config_{config} {
    ++constructed;
  }

  [[nodiscard]] rgpot::PotCaps caps() const noexcept {
    return {.reentrancy = rgpot::Reentrancy::PerInstance, .batched = true};
  }

  void forceBatch(const rgpot::ForceBatch &batch) const {
    batches.push_back(batch.nSystems);
    for (std::size_t s = 0; s < batch.nSystems; ++s) {
      const rgpot::ForceInput &in = batch.in[s];
      rgpot::ForceOut &out = batch.out[s];
      const auto atoms = static_cast<long>(in.nAtoms);
      const Eigen::Map<const AtomMatrix> positions(in.pos, atoms, 3);
      Eigen::Map<AtomMatrix> forces(out.F, atoms, 3);
      forces.setZero();
      out.energy = 0.0;
      for (long i = 0; i < atoms; ++i) {
        for (long j = i + 1; j < atoms; ++j) {
          const Eigen::RowVector3d d = positions.row(i) - positions.row(j);
          const double stretch = d.norm() - config_.length;
          out.energy += 0.5 * config_.stiffness * stretch * stretch;
          const Eigen::RowVector3d pull =
              config_.stiffness * stretch * d.normalized();
          forces.row(i) -= pull;
          forces.row(j) += pull;
        }
      }
    }
  }

#ifdef RGPOT_HAS_CACHE
  void setCache(rgpot::cache::PotentialCache *) {}
#endif

private:
  Config config_;
};

} // namespace
} // namespace tests

template <>
struct eonc::ImagesShareKernel<tests::SpringKernel<true>> : std::true_type {};

namespace tests {

namespace {

struct Band {
  std::vector<double> energies;
  std::vector<AtomMatrix> forces;
  std::vector<std::size_t> batches;
  std::size_t constructed{0};
  std::size_t potentials{0}; ///< Different instances behind the inner images.
};

template <bool Shared> Band evaluateBand() {
  using Kernel = SpringKernel<Shared>;
  Kernel::constructed = 0;
  Kernel::batches.clear();

  Parameters params;
  ParametersLoadAccess::neb_options(params).image_count = 5;
  ParametersLoadAccess::neb_options(params).initialization.method =
      NEBInit::LINEAR;
  ParametersLoadAccess::neb_options(params).endpoints.minimize = false;
  const auto pot = eonc::helpers::sharePotential(makeRgpot<Kernel>(
      PotType::LJ, params, typename Kernel::Config{.stiffness = 3.0}));

  AtomMatrix start(4, 3);
  start << 0.0, 0.0, 0.0, 1.2, 0.1, 0.0, 0.3, 1.1, 0.2, 0.9, 0.8, 1.3;
  AtomMatrix stop = start;
  stop(3, 0) -= 0.7;
  stop(2, 2) += 0.4;
  const auto endpoint = [&](const AtomMatrix &positions) {
    auto matter = std::make_shared<Matter>(pot, params);
    matter->resize(positions.rows());
    matter->setAtomicNrs(VectorXi::Ones(positions.rows()));
    matter->setPeriodic(false);
    matter->setPositions(positions);
    return matter;
  };
  NudgedElasticBand band(endpoint(start), endpoint(stop), params, pot);
  band.updateForces();

  Band out;
  out.batches = Kernel::batches;
  out.constructed = Kernel::constructed;
  std::vector<const Potential *> seen;
  for (long i = 1; i <= band.numImages; ++i) {
    Matter &image = *band.path[i];
    out.energies.push_back(image.getPotentialEnergy());
    out.forces.push_back(image.getForcesRaw());
    const Potential *behind = image.getPotential().get();
    if (std::find(seen.begin(), seen.end(), behind) == seen.end()) {
      seen.push_back(behind);
    }
  }
  out.potentials = seen.size();
  return out;
}

} // namespace

TEST_CASE("A band takes one shared model in one call per step",
          "[pot][gpr][neb]") {
  const Band shared = evaluateBand<true>();
  // Both endpoints in one call, then the five images in one call.
  REQUIRE(shared.batches == std::vector<std::size_t>{2, 5});
  REQUIRE(shared.constructed == 1);
  REQUIRE(shared.potentials == 1);

  // The kernel the trait does not name keeps an instance per image, and
  // the band comes out the same.
  const Band separate = evaluateBand<false>();
  REQUIRE(separate.constructed == 6);
  REQUIRE(separate.potentials == 5);
  REQUIRE(separate.energies == shared.energies);
  REQUIRE(separate.forces.size() == shared.forces.size());
  for (std::size_t i = 0; i < shared.forces.size(); ++i) {
    REQUIRE(separate.forces[i] == shared.forces[i]);
    REQUIRE(shared.forces[i].norm() > 0.1);
  }
}

TEST_CASE("Only a model that keeps nothing of a geometry is shared",
          "[pot][gpr]") {
  STATIC_REQUIRE(eonc::ImagesShareKernel<rgpot::GPRPot>::value);
  STATIC_REQUIRE_FALSE(eonc::ImagesShareKernel<rgpot::LJPot>::value);

  Parameters params;
  const auto shared = makeRgpot<SpringKernel<true>>(
      PotType::LJ, params, SpringKernel<true>::Config{});
  REQUIRE_FALSE(shared->needsPerImageInstance());
  // One thread at a time, all the same.
  REQUIRE_FALSE(shared->isThreadSafe());
  REQUIRE_FALSE(shared->isSharedInstanceThreadSafe());
  REQUIRE(shared->supportsBatchEvaluation());
}

#ifndef EON_TEST_HAS_GPRPOT

TEST_CASE("potential = gpr names what a client without GPRPot lacks",
          "[pot][gpr]") {
  Parameters params;
  REQUIRE_THROWS_WITH(
      eonc::helpers::makePotential(PotType::GPR, params),
      Catch::Matchers::ContainsSubstring("needs an rgpot with GPRPot"));
}

#else

TEST_CASE("Each word of [GPRPot] is checked before the model is read",
          "[pot][gpr]") {
  using Options = eonc::gpr_pot_options_t;
  struct Row {
    std::string Options::*key;
    const char *name;
    std::vector<std::string> words;
  };
  const std::vector<Row> rows = {
      {&Options::process, "process", {"gaussian", "student_t"}},
      {&Options::fit_objective,
       "fit_objective",
       {"maximum_a_posteriori", "marginal_likelihood"}},
      {&Options::prior_mean, "prior_mean", {"constant", "zbl", "morse"}},
      {&Options::posterior_solver,
       "posterior_solver",
       {"library_default", "hs_svd", "cholesky"}},
  };
  // The archive is absent, so a word that is accepted gets as far as that.
  const auto build = [](const Row &row, const std::string &word) {
    Parameters params;
    auto &options = ParametersLoadAccess::gpr_pot_options(params);
    options.training_path = "absent-training.npz";
    options.*row.key = word;
    return eonc::helpers::makePotential(PotType::GPR, params);
  };
  for (const Row &row : rows) {
    for (const std::string &word : row.words) {
      CAPTURE(row.name, word);
      REQUIRE_THROWS_WITH(
          build(row, word),
          Catch::Matchers::ContainsSubstring("absent-training.npz"));
    }
    std::string known;
    for (const std::string &word : row.words) {
      known += (known.empty() ? "" : ", ") + word;
    }
    REQUIRE_THROWS_WITH(build(row, "other"),
                        Catch::Matchers::Equals(std::string("[GPRPot] ") +
                                                row.name +
                                                " = other is not one of " +
                                                known));
  }
  REQUIRE_THROWS_WITH(
      build(rows[0], "Student_T"),
      Catch::Matchers::ContainsSubstring("absent-training.npz"));
}

TEST_CASE("potential = gpr takes one source of the model", "[pot][gpr]") {
  Parameters neither;
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::GPR, neither),
                    std::invalid_argument);

  Parameters both;
  ParametersLoadAccess::gpr_pot_options(both).model_path = "gp-state.npz";
  ParametersLoadAccess::gpr_pot_options(both).training_path = "rows.npz";
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::GPR, both),
                    std::invalid_argument);

  // A trained state fixes the fit.
  Parameters refit;
  ParametersLoadAccess::gpr_pot_options(refit).model_path = "gp-state.npz";
  ParametersLoadAccess::gpr_pot_options(refit).max_iterations = 20;
  REQUIRE_THROWS_AS(eonc::helpers::makePotential(PotType::GPR, refit),
                    std::invalid_argument);
}

TEST_CASE("The iteration limit of a fit is positive", "[pot][gpr]") {
  Parameters params;
  ParametersLoadAccess::gpr_pot_options(params).training_path = "rows.npz";
  ParametersLoadAccess::gpr_pot_options(params).max_iterations = -1;
  REQUIRE_THROWS_WITH(
      eonc::helpers::makePotential(PotType::GPR, params),
      Catch::Matchers::Equals("[GPRPot] max_iterations must be at least 1"));
}

TEST_CASE("The defaults of [GPRPot] are those of rgpot::GPRConfig",
          "[pot][gpr]") {
  const Parameters params;
  const auto &options = params.gpr_pot_options();
  const rgpot::GPRConfig config;
  REQUIRE(options.model_path == config.model_path);
  REQUIRE(options.training_path == config.training_path);
  REQUIRE(options.library_path == config.library_path);
  REQUIRE(config.process == rgpot::GPRProcess::Gaussian);
  REQUIRE(options.process == "gaussian");
  REQUIRE(config.fit_objective == rgpot::GPRFitObjective::MaximumAPosteriori);
  REQUIRE(options.fit_objective == "maximum_a_posteriori");
  REQUIRE(config.prior_mean == rgpot::GPRPriorMean::Constant);
  REQUIRE(options.prior_mean == "constant");
  REQUIRE(options.likelihood_noise_variance ==
          config.likelihood_noise_variance);
  REQUIRE(static_cast<std::uint32_t>(options.max_iterations) ==
          config.max_iterations);
  REQUIRE(options.function_tolerance == config.function_tolerance);
  REQUIRE(options.solution_tolerance == config.solution_tolerance);
  REQUIRE(options.student_t_shape == config.student_t_shape);
  REQUIRE(options.student_t_scale == config.student_t_scale);
  REQUIRE(options.frozen_activation_radius == config.frozen_activation_radius);
  REQUIRE(options.rff_features == config.rff_features);
  REQUIRE(options.rff_force_tolerance_fraction ==
          config.rff_force_tolerance_fraction);
  REQUIRE(options.use_rigid_null_deflation == config.use_rigid_null_deflation);
  REQUIRE(config.posterior_solver == rgpot::GPRPosteriorSolver::LibraryDefault);
  REQUIRE(options.posterior_solver == "library_default");
  REQUIRE(options.jitter_variance == config.jitter_variance);
  REQUIRE(options.answer_outside_support == config.answer_outside_support);
  REQUIRE(options.predict_variance == config.predict_variance);
}

#endif

} // namespace tests
