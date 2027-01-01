/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
*/
#include "eon/LinebJob.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/LinebSeed.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#include "eon/Tunneling.h"

#ifdef WITH_RGINSTANTON
#include <rginstanton.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <nlohmann/json.hpp>
#include <string>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("linebAvailable matches the linked rginstanton lineb C API",
          "[lineb][rginstanton]") {
#ifdef WITH_RGINSTANTON
  REQUIRE(eonc::linebAvailable());
#else
  REQUIRE_FALSE(eonc::linebAvailable());
#endif
}

TEST_CASE("lineb config default fills paper spring and endpoint scale",
          "[lineb][rginstanton]") {
#ifndef WITH_RGINSTANTON
  SKIP("rginstanton without rginstanton_lineb_solve");
#else
  rginstanton_lineb_config_t cfg{};
  REQUIRE(rginstanton_lineb_config_default(1e-3, 2e-3, &cfg) == RGINSTANTON_OK);
  REQUIRE(cfg.opt_tol == Catch::Approx(1e-3));
  REQUIRE(cfg.perp_tol == Catch::Approx(2e-3));
  REQUIRE(cfg.spring == Catch::Approx(0.1));
  REQUIRE(cfg.endpoint_scale == Catch::Approx(0.2));
  REQUIRE(cfg.time_step == Catch::Approx(0.1));
  REQUIRE(cfg.max_move == Catch::Approx(0.2));
  REQUIRE(cfg.turning_width == Catch::Approx(1e-3));
  REQUIRE(cfg.quadrature_pairs == 4);
#endif
}

TEST_CASE("a rate warns unless its orbit has one negative mode", "[lineb]") {
  CHECK(eonc::linebModeWarning(1).empty());
  CHECK_THAT(eonc::linebModeWarning(0),
             Catch::Matchers::ContainsSubstring("has 0 negative modes"));
  CHECK_THAT(eonc::linebModeWarning(117),
             Catch::Matchers::ContainsSubstring("has 117 negative modes"));
}

TEST_CASE("LinebJob refuses a build without the lineb C API", "[lineb]") {
  if (eonc::linebAvailable()) {
    SKIP("lineb C API is present");
  }
  Parameters params;
  ParametersLoadAccess::main_options(params).job = JobType::Lineb;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;
  ParametersLoadAccess::lineb_options(params).initial_path = "neb.con";
  ParametersLoadAccess::lineb_options(params).energy = 0.1;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::MORSE_PT, params));
  eonc::LinebJob job(pot, params);
  REQUIRE_THROWS_WITH(
      job.run(), Catch::Matchers::ContainsSubstring("rginstanton_lineb_solve"));
}

namespace {

// An atom of mass 1.008 swings from one end of a diatomic to the other over a
// barrier in the angle, in atomic units. No box enters.
struct SwingPotential final : eonc::Potential {
  static constexpr double barrier = 0.05;
  static constexpr double energy = 0.2 * barrier;
  static constexpr double dalton = 1822.888;
  // The least action over the internal coordinates at `energy`.
  static constexpr double leastAction = 45.38555;

  SwingPotential()
      : Potential(eonc::PotType::LJ) {}

  [[nodiscard]] bool requiresIsolatedMoleculeLayout() const noexcept override {
    return true;
  }

  void force(long, const double *positions, const int *, double *forces,
             double *value, double *variance, const double *) override {
    const Eigen::Map<const AtomMatrix> x(positions, 3, 3);
    const double a = 12.0 / 26.0, b = 14.0 / 26.0;
    const Eigen::RowVector3d bond = x.row(1) - x.row(0);
    const Eigen::RowVector3d arm = x.row(2) - a * x.row(0) - b * x.row(1);
    const double r = bond.norm(), q = arm.norm();
    const double c = bond.dot(arm) / (r * q);
    *value = 0.5 * std::pow(r - 2.2, 2) + 0.2 * std::pow(q - 2.6, 2) +
             barrier * (1.0 - c * c);
    const double turn = -2.0 * barrier * c;
    const Eigen::RowVector3d alongBond =
        bond * ((r - 2.2) / r - turn * c / (r * r)) + arm * (turn / (r * q));
    const Eigen::RowVector3d alongArm =
        arm * (0.4 * (q - 2.6) / q - turn * c / (q * q)) +
        bond * (turn / (r * q));
    Eigen::Map<AtomMatrix> f(forces, 3, 3);
    f.row(0) = alongBond + a * alongArm;
    f.row(1) = b * alongArm - alongBond;
    f.row(2) = -alongArm;
    if (variance != nullptr) {
      *variance = 0.0;
    }
  }
};

} // namespace

TEST_CASE("a molecule that turns far along the band takes the least action",
          "[lineb][rginstanton][integration]") {
  if (!eonc::linebAvailable()) {
    SKIP("rginstanton without rginstanton_lineb_solve");
  }
  constexpr int images = 17;
  constexpr double pi = 3.14159265358979323846;
  Parameters params;
  ParametersLoadAccess::main_options(params).job = JobType::Lineb;
  ParametersLoadAccess::main_options(params).parallel = false;
  auto &lineb = ParametersLoadAccess::lineb_options(params);
  const double width = 5.0 * std::sqrt(SwingPotential::dalton);
  const double root = std::sqrt(SwingPotential::energy);
  lineb.initial_path = "swing.con";
  lineb.energy = SwingPotential::energy;
  lineb.opt_tol = lineb.perp_tol = 1e-5 * root;
  lineb.spring = lineb.endpoint_scale = 0.3 * root / width;
  lineb.time_step = 0.1 * std::sqrt(width / root);
  lineb.max_move = 0.05 * width;
  lineb.max_steps = 1000;
  lineb.endpoint_convergence = true;
  lineb.hbar = 1.0;
  lineb.boltzmann = 3.166811563e-6;
  lineb.molecular = true;

  auto pot = std::make_shared<SwingPotential>();
  std::vector<std::shared_ptr<Matter>> seed;
  for (int i = 0; i < images; ++i) {
    auto image = std::make_shared<Matter>(pot, params);
    image->resize(3);
    image->setCell(20.0 * Matrix3d::Identity());
    const std::array<int, 3> numbers{6, 7, 1};
    const std::array<double, 3> masses{12.0, 14.0, 1.008};
    for (int atom = 0; atom < 3; ++atom) {
      image->setAtomicNr(atom, numbers[static_cast<size_t>(atom)]);
      image->setMass(atom, SwingPotential::dalton *
                               masses[static_cast<size_t>(atom)]);
    }
    const double t = 0.1 + (pi - 0.2) * i / (images - 1);
    AtomMatrix x(3, 3);
    x << -1.1, 0, 0, 1.1, 0, 0, 2.6 * std::cos(t), 2.6 * std::sin(t), 0;
    image->setPositions(x);
    seed.push_back(std::move(image));
  }
  REQUIRE(eonc::io::io_ok(eonc::io::writeNebPath(
      "swing.con", seed,
      std::vector<eonc::io::ConFrameMetadata>(seed.size()))));

  const auto run = [&] {
    eonc::LinebJob(pot, params).run();
    const auto frame = readcon::read_first_frame("lineb.con");
    return nlohmann::json::parse(frame.metadata_json()).at("lineb");
  };
  const auto result = run();
  CHECK(result.at("adjacent_alignment") == true);
  CHECK(result.at("action").get<double>() ==
        Catch::Approx(SwingPotential::leastAction).margin(1e-3));
  lineb.adjacent_alignment = false;
  try {
    const auto first = run();
    CHECK(first.at("adjacent_alignment") == false);
    CHECK(first.at("action").get<double>() > SwingPotential::leastAction + 1.0);
  } catch (const std::runtime_error &unconverged) {
    // rginstanton 0.1.0 finds no path with this fit.
    CHECK_THAT(unconverged.what(),
               Catch::Matchers::ContainsSubstring("lineb: rginstanton"));
  }
}

TEST_CASE("LinebJob runs a fixed-energy seeded Morse band when available",
          "[lineb][rginstanton][integration]") {
  if (!eonc::linebAvailable()) {
    SKIP("rginstanton without rginstanton_lineb_solve");
  }

  Parameters params;
  ParametersLoadAccess::main_options(params).job = JobType::Lineb;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::potential_options(params).potential = PotType::MORSE_PT;

  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::MORSE_PT, params));
  auto &lineb = ParametersLoadAccess::lineb_options(params);
  lineb.opt_tol = 1e-2;
  lineb.perp_tol = 1e-2;
  lineb.max_steps = 200;
  lineb.beads = 0;
  lineb.molecular = false;
  lineb.hbar = eonc::tunneling::kHbar;
  lineb.boltzmann = eonc::tunneling::kBoltzmann;

  SECTION("a one-sided cluster displacement cannot produce a tunneling path") {
    auto reactant = std::make_shared<Matter>(pot, params);
    auto product = std::make_shared<Matter>(pot, params);
    REQUIRE(eonc::io::io_ok(reactant->con2matter(std::string("reactant.con"))));
    REQUIRE(eonc::io::io_ok(product->con2matter(std::string("product.con"))));

    // Interpolate the original cluster displacement under the Pt Morse
    // potential.
    std::vector<std::shared_ptr<Matter>> seed;
    seed.push_back(std::make_shared<Matter>(*reactant));
    auto mid = std::make_shared<Matter>(*reactant);
    const AtomMatrix r0 = reactant->getPositions();
    const AtomMatrix r1 = product->getPositions();
    mid->setPositions(0.5 * (r0 + r1));
    seed.push_back(mid);
    seed.push_back(std::make_shared<Matter>(*product));

    const double e0 = seed[0]->getPotentialEnergy();
    const double e1 = seed[1]->getPotentialEnergy();
    const double e2 = seed[2]->getPotentialEnergy();
    lineb.energy = e0 + 0.25 * (e1 - e0);
    REQUIRE(e0 < lineb.energy);
    REQUIRE(e1 > lineb.energy);
    REQUIRE(e2 > e1);
    std::vector<eonc::io::ConFrameMetadata> metas(seed.size());
    for (size_t i = 0; i < seed.size(); ++i) {
      metas[i].energy = seed[i]->getPotentialEnergy();
    }
    REQUIRE(
        eonc::io::io_ok(eonc::io::writeNebPath("lineb_seed.con", seed, metas)));

    lineb.initial_path = "lineb_seed.con";
    eonc::LinebJob job(pot, params);
    REQUIRE_THROWS_WITH(
        job.run(),
        Catch::Matchers::ContainsSubstring("product-side crossing") ||
            Catch::Matchers::ContainsSubstring("STALLED"));
  }

  SECTION("both sides of the Morse barrier reach the target energy") {
    const char *systems = std::getenv("EON_TEST_SYSTEMS_DIR");
    REQUIRE(systems != nullptr);
    const auto example = std::filesystem::path(systems) /
                         "../../../../examples/lineb-morse/seed.con";
    lineb.initial_path = example.string();
    auto seed = eonc::lineb::loadSeedBand(params, pot, lineb.initial_path);
    REQUIRE(seed.size() == 3);
    const double e0 = seed.front()->getPotentialEnergy();
    const double e1 = seed[1]->getPotentialEnergy();
    lineb.energy = e0 + 0.25 * (e1 - e0);
    REQUIRE(e0 < lineb.energy);
    REQUIRE(e1 > lineb.energy);
    REQUIRE(seed.back()->getPotentialEnergy() < lineb.energy);
    eonc::LinebJob job(pot, params);
    const auto files = job.run();
    REQUIRE_FALSE(files.empty());

    std::ifstream results("results.dat");
    REQUIRE(results.good());
    std::string blob((std::istreambuf_iterator<char>(results)),
                     std::istreambuf_iterator<char>());
    REQUIRE(blob.find("action") != std::string::npos);
    REQUIRE(blob.find("log_rate_over_reactant") != std::string::npos);
    REQUIRE(std::filesystem::exists("lineb.con"));
    const auto frame = readcon::read_first_frame("lineb.con");
    const auto metadata = nlohmann::json::parse(frame.metadata_json());
    REQUIRE(metadata.at("lineb").at("spectrum").is_null());
    REQUIRE(metadata.at("lineb").at("replica_clock") == "quadrature");
    REQUIRE(metadata.at("lineb").at("adjacent_alignment") == false);
#ifdef WITH_RGINSTANTON
    lineb.beads = 8;
    eonc::LinebJob rateJob(pot, params);
    const auto callsBeforeRateJob = pot->forceCallCounter.load();
    const auto rateFiles = rateJob.run();
    REQUIRE_FALSE(rateFiles.empty());
    const auto rateFrame = readcon::read_first_frame("lineb.con");
    const auto rateMetadata = nlohmann::json::parse(rateFrame.metadata_json());
    const auto &rate = rateMetadata.at("lineb");
    REQUIRE(rate.at("hbar") == lineb.hbar);
    REQUIRE(rate.at("boltzmann") == lineb.boltzmann);
    REQUIRE(rate.at("molecular") == lineb.molecular);
    REQUIRE(rate.at("potential_calls").at("total").get<size_t>() ==
            pot->forceCallCounter.load() - callsBeforeRateJob);
    // One mobile atom contributes three coordinates per replica. The
    // imaginary-time translation removes one mode from the full ring.
    REQUIRE(rate.at("spectrum").at("modes") == 3 * lineb.beads - 1);
    REQUIRE(rate.at("spectrum").at("negative_modes").is_number_integer());
    REQUIRE(rate.at("log_rate_over_reactant").is_number());
    REQUIRE(std::find(rateFiles.begin(), rateFiles.end(), "lineb-orbit.con") !=
            rateFiles.end());
    const auto frames = readcon::read_all_frames("lineb-orbit.con");
    REQUIRE(frames.size() == static_cast<size_t>(lineb.beads));
    std::vector<std::array<double, 3>> coordinates, gradients;
    double mass = 0;
    for (const auto &bead : frames) {
      const auto info = nlohmann::json::parse(bead.metadata_json());
      REQUIRE(info.at("temperature_K") == rate.at("temperature"));
      REQUIRE(info.at("tau_over_beta").get<double>() ==
              Catch::Approx(static_cast<double>(coordinates.size()) /
                            frames.size()));
      REQUIRE(info.at("evaluation_counts") ==
              rateMetadata.at("evaluation_counts"));
      const auto &observed = info.at("lineb_orbit");
      REQUIRE(observed.at("mobile_atom_ids").size() == 1);
      const auto id = observed.at("mobile_atom_ids").at(0).get<uint64_t>();
      const auto atoms = bead.atoms();
      const auto atom =
          std::find_if(atoms.begin(), atoms.end(),
                       [id](const auto &a) { return a.atom_id == id; });
      REQUIRE(atom != atoms.end());
      coordinates.push_back({atom->x, atom->y, atom->z});
      gradients.push_back(observed.at("gradients_eV_per_angstrom")
                              .at(0)
                              .get<std::array<double, 3>>());
      mass = atom->mass;
    }
    const auto n = frames.size();
    const double spring =
        mass * std::pow(n / (2 * rate.at("half_period").get<double>()), 2);
    double maxAbs = 0, sumSquares = 0;
    for (size_t b = 0; b < n; ++b) {
      for (size_t c = 0; c < 3; ++c) {
        const double residual =
            gradients[b][c] +
            spring * ((coordinates[b][c] - coordinates[(b + n - 1) % n][c]) +
                      (coordinates[b][c] - coordinates[(b + 1) % n][c]));
        maxAbs = std::max(maxAbs, std::abs(residual));
        sumSquares += residual * residual;
      }
    }
    const auto &summary = rate.at("stationarity");
    REQUIRE(summary.at("max_abs_eV_per_angstrom").get<double>() ==
            Catch::Approx(maxAbs).margin(1e-10));
    REQUIRE(summary.at("rms_eV_per_angstrom").get<double>() ==
            Catch::Approx(std::sqrt(sumSquares / (3 * n))).margin(1e-10));
    lineb.interpolated_force_clock = true;
    eonc::LinebJob clockJob(pot, params);
    clockJob.run();
    const auto clockFrame = readcon::read_first_frame("lineb-orbit.con");
    const auto clockMetadata =
        nlohmann::json::parse(clockFrame.metadata_json());
    const auto &clock = clockMetadata.at("lineb");
    REQUIRE(clock.at("replica_clock") == "interpolated_force_verlet");
    REQUIRE(clock.at("surface_calls").at("dynamics").get<size_t>() ==
            seed.size() + 1);
    const auto &turn = clock.at("turning");
    const auto launch = turn.at("launch_image").get<size_t>();
    REQUIRE((launch == 0 || launch == seed.size() - 1));
    REQUIRE(turn.at("return_energy_minus_target_eV").is_number());
    REQUIRE(turn.at("max_cartesian_displacement_angstrom").is_number());
    lineb.interpolated_hessian = true;
    lineb.image_hessian_step = 0.005;
    eonc::LinebJob imageRateJob(pot, params);
    imageRateJob.run();
    const auto imageFrame = readcon::read_first_frame("lineb-orbit.con");
    const auto imageMetadata =
        nlohmann::json::parse(imageFrame.metadata_json());
    const auto &imageRate = imageMetadata.at("lineb");
    REQUIRE(imageRate.at("hessian") == "interpolated_images");
    REQUIRE(imageRate.at("image_hessian_step_angstrom").get<double>() ==
            Catch::Approx(lineb.image_hessian_step));
    const auto &cost = imageRate.at("rate_calls");
    REQUIRE(cost.at("curvature").get<size_t>() == 2 * 3 * seed.size());
    REQUIRE(cost.at("bead").get<long>() == lineb.beads);
    REQUIRE(imageRate.at("surface_calls").at("rate").get<size_t>() ==
            cost.at("curvature").get<size_t>() + cost.at("bead").get<size_t>());
#endif
  }
}

} // namespace tests
