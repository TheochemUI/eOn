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
#include "eon/LinebJob.h"

#include "eon/ConFileIO.h"
#include "eon/EonLogger.h"
#include "eon/JobResult.h"
#include "eon/LinebSeed.h"
#include "eon/Matter.h"
#include "eon/ParametersSSOT.h"
#include "eon/PotRegistry.h"
#include "eon/Potential.h"
#include "eon/potentials/RgpotAdapter/ResultCache.h"

#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <nlohmann/json.hpp>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef WITH_RGINSTANTON
#include <rginstanton.h>
#endif

namespace eonc {

bool linebAvailable() {
#ifdef WITH_RGINSTANTON
  return (rginstanton_abi_version() >> 16) == RGINSTANTON_ABI_MAJOR;
#else
  return false;
#endif
}

std::string linebModeWarning(int64_t negativeModes) {
  if (negativeModes == 1) {
    return {};
  }
  return "[Lineb] The orbit has " + std::to_string(negativeModes) +
         " negative modes and an instanton has one, so log_rate_over_reactant "
         "is not a tunneling rate. Common causes are noise in the forces, a "
         "free molecule with molecular = false, and an energy at which the "
         "period grows with the energy.";
}

namespace {

#ifdef WITH_RGINSTANTON

#ifdef RGINSTANTON_LINEB_MAX_BEADS
static_assert(config::kLinebMaxBeads == RGINSTANTON_LINEB_MAX_BEADS);
static_assert(config::kLinebMaxQuadraturePairs ==
              RGINSTANTON_LINEB_MAX_QUADRATURE_PAIRS);
#endif

struct LinebSurface {
  Matter *probe = nullptr;
  std::vector<long> freeAtoms;
  int64_t surfaceRows = 0;
  std::exception_ptr failure{};
};

/// Map free-atom positions into the full Matter and write energy plus
/// energy gradients (minus forces) for those atoms. Same sign convention
/// as XtsciIrc / Instanton.
rginstanton_status_t surfaceCallback(void *user,
                                     rginstanton_surface_request_t *req) {
  auto *ctx = static_cast<LinebSurface *>(user);
  if (ctx == nullptr || ctx->probe == nullptr || req == nullptr ||
      req->positions == nullptr || req->energies == nullptr ||
      req->gradients == nullptr) {
    return RGINSTANTON_SURFACE_FAILED;
  }
  const auto nFree = static_cast<int64_t>(ctx->freeAtoms.size());
  if (req->n_atoms != nFree) {
    return RGINSTANTON_SHAPE;
  }

  const int64_t nImages =
      (req->flags & RGINSTANTON_REQ_ONE_IMAGE) ? 1 : req->n_images;
  if (nImages < 1) {
    return RGINSTANTON_SHAPE;
  }

  try {
    AtomMatrix pos = ctx->probe->getPositions();
    for (int64_t image = 0; image < nImages; ++image) {
      const double *xyz = req->positions + image * nFree * 3;
      for (int64_t a = 0; a < nFree; ++a) {
        const long atom = ctx->freeAtoms[static_cast<size_t>(a)];
        pos(atom, 0) = xyz[3 * a + 0];
        pos(atom, 1) = xyz[3 * a + 1];
        pos(atom, 2) = xyz[3 * a + 2];
      }
      ctx->probe->setPositions(pos);
      req->energies[image] = ctx->probe->getPotentialEnergy();
      const AtomMatrix forces = ctx->probe->getForces();
      double *grad = req->gradients + image * nFree * 3;
      for (int64_t a = 0; a < nFree; ++a) {
        const long atom = ctx->freeAtoms[static_cast<size_t>(a)];
        grad[3 * a + 0] = -forces(atom, 0);
        grad[3 * a + 1] = -forces(atom, 1);
        grad[3 * a + 2] = -forces(atom, 2);
      }
    }
    ctx->surfaceRows += nImages;
    return RGINSTANTON_OK;
  } catch (...) {
    ctx->failure = std::current_exception();
    return RGINSTANTON_SURFACE_FAILED;
  }
}

void writeRateOrbit(const std::string &filename, const Matter &seed,
                    const std::vector<long> &freeAtoms,
                    const std::vector<double> &positions,
                    const std::vector<double> &gradients,
                    nlohmann::json metadata) {
  Matter bead(seed);
  // Preserve the continuous Cartesian path across periodic cell boundaries.
  // The copy is only serialized; the potential is never called on it.
  bead.setPeriodic(false);
  AtomMatrix xyz = bead.getPositions();
  const size_t width = 3 * freeAtoms.size();
  std::vector<readcon::ConFrame> frames;
  const auto numBeads = positions.size() / width;
  frames.reserve(numBeads);
  metadata["temperature_K"] = metadata.at("lineb").at("temperature");
  auto &observed = metadata["lineb_orbit"];
  for (const auto atom : freeAtoms) {
    observed["mobile_atom_ids"].push_back(bead.getAtomIndex(atom));
  }
  for (size_t offset = 0; offset < positions.size(); offset += width) {
    auto &rows = observed["gradients_eV_per_angstrom"];
    rows = nlohmann::json::array();
    for (size_t a = 0; a < freeAtoms.size(); ++a) {
      const size_t k = offset + 3 * a;
      xyz.row(freeAtoms[a]) =
          Eigen::Map<const Eigen::RowVector3d>(positions.data() + k);
      rows.push_back({gradients[k], gradients[k + 1], gradients[k + 2]});
    }
    bead.setPositions(xyz);
    io::ConFrameMetadata frame;
    frame.frame_index = frames.size();
    metadata["tau_over_beta"] = static_cast<double>(frames.size()) / numBeads;
    frame.write_con_forces = false;
    frame.raw_json = metadata.dump();
    frames.push_back(io::matterToConFrame(bead, &frame));
  }
  if (!io::io_ok(io::writeConFrames(filename, frames))) {
    throw std::runtime_error("lineb: cannot write " + filename);
  }
}

void unpackPositions(const std::vector<double> &flat,
                     const std::vector<long> &freeAtoms,
                     std::vector<std::shared_ptr<Matter>> &band) {
  const auto nFree = freeAtoms.size();
  if (nFree == 0 || flat.size() % (nFree * 3) != 0) {
    throw std::runtime_error("lineb: optimized path has the wrong length");
  }
  const size_t nImages = flat.size() / (nFree * 3);
  if (nImages != band.size()) {
    throw std::runtime_error("lineb: optimized path image count changed");
  }
  for (size_t i = 0; i < nImages; ++i) {
    AtomMatrix pos = band[i]->getPositions();
    for (size_t a = 0; a < nFree; ++a) {
      const long atom = freeAtoms[a];
      const size_t base = (i * nFree + a) * 3;
      pos(atom, 0) = flat[base + 0];
      pos(atom, 1) = flat[base + 1];
      pos(atom, 2) = flat[base + 2];
    }
    band[i]->setPositions(pos);
  }
}

#endif // WITH_RGINSTANTON

} // namespace

std::vector<std::string> LinebJob::run(void) {
  if (!linebAvailable()) {
    throw std::runtime_error("lineb: needs -Dwith_rginstanton=true with an "
                             "rginstanton library exporting "
                             "rginstanton_lineb_solve_counted_rate");
  }

#ifdef WITH_RGINSTANTON
  const auto &o = params.lineb_options();
  if (!(o.energy < std::numeric_limits<double>::infinity()) ||
      !std::isfinite(o.energy)) {
    throw std::runtime_error("lineb: [Lineb] energy must be a finite tunneling "
                             "energy below the barrier");
  }
  if (o.max_steps < 1) {
    throw std::runtime_error("lineb: [Lineb] max_steps must be at least 1");
  }
  if (o.beads < 0) {
    throw std::runtime_error(
        "lineb: [Lineb] beads must be nonnegative (0 is path only)");
  }

#ifdef RGPOT_HAS_CACHE
  std::optional<ScopedRgpotCache> resultCache;
  if (!o.result_cache.empty()) {
    if (auto *provider = dynamic_cast<RgpotCacheProvider *>(pot.get()))
      resultCache.emplace(*provider, o.result_cache);
    else if (auto *engine = dynamic_cast<RgpotEngineCacheProvider *>(pot.get()))
      resultCache.emplace(*engine, o.result_cache);
    else
      throw std::runtime_error("lineb: result_cache requires an rgpot adapter");
  }
  const auto cacheCounts = [&] {
    return resultCache ? resultCache->counts() : rgpot::cache::EvalCounts{};
  };
  const auto cacheAtStart = cacheCounts();
#else
  if (!o.result_cache.empty()) {
    throw std::runtime_error(
        "lineb: result_cache requires rgpot built with cache support");
  }
#endif
  const auto jobStart = pot->forceCallCounter.load();
  auto band = lineb::loadSeedBand(params, pot, o.initial_path);
  std::vector<long> freeAtoms;
  std::vector<double> masses;
  lineb::collectFreeAtoms(*band.front(), freeAtoms, masses);
  for (size_t i = 1; i < band.size(); ++i) {
    std::vector<long> otherFree;
    std::vector<double> otherMasses;
    lineb::collectFreeAtoms(*band[i], otherFree, otherMasses);
    if (otherFree != freeAtoms) {
      throw std::runtime_error(
          "lineb: every seed image must share the same free-atom mask");
    }
  }

  std::vector<double> positions;
  // Unwrapped Cartesian for the C API only; Matter stays on its wrapped seed.
  lineb::packSeedCartesian(band, freeAtoms, o.molecular, positions);
  std::vector<double> optimized(positions.size(), 0.0);

  rginstanton_lineb_config_t cfg{};
  const rginstanton_status_t cfgRc =
      rginstanton_lineb_config_default(o.opt_tol, o.perp_tol, &cfg);
  if (cfgRc != RGINSTANTON_OK) {
    throw std::runtime_error(
        std::string("lineb: rginstanton_lineb_config_default: ") +
        rginstanton_status_name(cfgRc));
  }
  cfg.spring = o.spring;
  cfg.endpoint_scale = o.endpoint_scale;
  cfg.time_step = o.time_step;
  cfg.max_move = o.max_move;
  cfg.turning_width = o.turning_width;
  cfg.hbar = o.hbar;
  cfg.boltzmann = o.boltzmann;
  cfg.quadrature_pairs = o.quadrature_pairs;

  Matter probe(*band.front());
  LinebSurface ctx{&probe, freeAtoms};

#ifdef RGPOT_HAS_CACHE
  const auto cacheAtSolve = cacheCounts();
#endif
  const auto solveStart = pot->forceCallCounter.load();
  rginstanton_lineb_result_t result{};
  const int32_t massMode =
      o.molecular
          ? (o.adjacent_alignment ? RGINSTANTON_LINEB_MASSES_MOLECULE_ADJACENT
                                  : RGINSTANTON_LINEB_MASSES_MOLECULE)
          : RGINSTANTON_LINEB_MASSES_COORDINATES;
  uint32_t options =
      (o.linear_seed ? RGINSTANTON_LINEB_LINEAR_SEED : 0u) |
      (o.endpoint_convergence ? RGINSTANTON_LINEB_ENDPOINT_CONVERGENCE : 0u);
  if (o.projected_verlet) {
    options |= RGINSTANTON_LINEB_PROJECTED_VERLET;
  }
  if (o.interpolated_force_clock) {
    options |= RGINSTANTON_LINEB_INTERPOLATED_FORCE_CLOCK;
  }
  rginstanton_lineb_counts_t counts{};
  int64_t negativeModes = -1;
  int64_t retainedModes = -1;
  const size_t width = 3 * freeAtoms.size();
  if (static_cast<size_t>(o.beads) > std::vector<double>().max_size() / width) {
    throw std::length_error("lineb: orbit exceeds addressable memory");
  }
  std::vector<double> orbitPositions(static_cast<size_t>(o.beads) * width);
  std::vector<double> orbitGradients(orbitPositions.size());
  rginstanton_lineb_orbit_t orbit{};
  orbit.capacity = orbitPositions.size();
  orbit.positions = orbitPositions.data();
  orbit.gradients = orbitGradients.data();
  rginstanton_lineb_turning_t turning{};
  if (o.interpolated_hessian) {
    options |= RGINSTANTON_LINEB_INTERPOLATED_HESSIAN;
  }
  rginstanton_lineb_rate_diagnostics_t rateDiagnostics{};
  const auto solve = [&](auto call, auto... extras) {
    return call(&cfg, static_cast<int64_t>(band.size()),
                static_cast<int64_t>(freeAtoms.size()), positions.data(),
                masses.data(), massMode, o.energy, o.max_steps, o.beads,
                surfaceCallback, &ctx, optimized.data(), &result,
                o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options,
                &counts, &negativeModes, &retainedModes,
                o.beads ? &orbit : nullptr, &turning,
                o.image_hessian_step > 0 ? &o.image_hessian_step : nullptr,
                &rateDiagnostics, extras...);
  };
#ifdef WITH_RGINSTANTON_SEARCH
  rginstanton_lineb_search_diagnostics_t search{};
  std::vector<int32_t> atomicNumbers;
  std::vector<int32_t> frozenNumbers;
  std::vector<double> frozenPositions;
  if (o.search_model == "gpridge") {
    const auto &reference = *band.front();
    const auto geometry = reference.getPositions();
    for (long atom = 0; atom < reference.numberOfAtoms(); ++atom) {
      const auto number = static_cast<int32_t>(reference.getAtomicNr(atom));
      if (reference.getFixed(atom)) {
        frozenNumbers.push_back(number);
        for (int axis = 0; axis < 3; ++axis)
          frozenPositions.push_back(geometry(atom, axis));
      } else {
        atomicNumbers.push_back(number);
      }
    }
  }
  const auto rc =
      o.search_model == "gpridge"
          ? solve(rginstanton_lineb_solve_configured,
                  o.resolved_search_fields.c_str(), atomicNumbers.data(),
                  static_cast<int64_t>(frozenNumbers.size()),
                  frozenNumbers.data(), frozenPositions.data(), &search)
          : solve(rginstanton_lineb_solve_counted_rate);
#else
  if (o.search_model == "gpridge")
    throw std::runtime_error("lineb: configured search support is unavailable");
  const auto rc = solve(rginstanton_lineb_solve_counted_rate);
#endif

  if (rc != RGINSTANTON_OK) {
    const char *solver = o.search_model == "gpridge"
                             ? "rginstanton_lineb_solve_configured"
                             : "rginstanton_lineb_solve_counted_rate";
    std::string message =
        std::string("lineb: ") + solver + ": " + rginstanton_status_name(rc);
    const char *detail = rginstanton_last_error();
    if (detail && *detail) {
      message += std::string(" (") + detail + ")";
    }
    if (ctx.failure) {
      try {
        std::rethrow_exception(ctx.failure);
      } catch (const std::exception &e) {
        message += std::string(": ") + e.what();
      } catch (...) {
        message += ": unknown potential exception";
      }
    }
    throw std::runtime_error(message);
  }

#ifdef RGPOT_HAS_CACHE
  const auto cacheAtOutput = cacheCounts();
#endif
  const auto solveEnd = pot->forceCallCounter.load();
  unpackPositions(optimized, freeAtoms, band);

  const std::string pathFile = "lineb.con";
  const std::string resultsFile = "results.dat";
  std::vector<io::ConFrameMetadata> metas(band.size());
  for (size_t i = 0; i < band.size(); ++i) {
    metas[i].energy = band[i]->getPotentialEnergy();
  }
  std::map<std::string, int64_t> solverCalls{
      {"seed", counts.seed},
      {"optimization", counts.optimizer},
      {"path_preparation", counts.preparation},
      {"quadrature", counts.quadrature},
      {"dynamics", counts.dynamics},
      {"rate", counts.rate}};
  int64_t classified = 0;
  for (const auto &entry : solverCalls)
    classified += entry.second;
  if (classified != ctx.surfaceRows)
    throw std::runtime_error("lineb: solver counts disagree with observed "
                             "configuration evaluations");
  solverCalls.emplace("total", ctx.surfaceRows);
  const auto outputEnd = pot->forceCallCounter.load();
  const std::map<std::string, size_t> potentialCalls{
      {"setup", solveStart - jobStart},
      {"solve", solveEnd - solveStart},
      {"output", outputEnd - solveEnd},
      {"total", outputEnd - jobStart}};
  const auto provenance = provenanceForJob(params, pot.get());
  nlohmann::json metadata = {
      {"evaluation_counts",
       {{"scope", "job"},
        {"boundary", "solver_callback_geometry"},
        {"surface_calls", solverCalls},
        {"potential_calls", potentialCalls},
        {"driver_rows_by_provider",
         {{provenance.rgpot_name, outputEnd - jobStart}}}}},
      {"lineb",
       {{"scope", "job"},
        {"energy", o.energy},
        {"hbar", o.hbar},
        {"boltzmann", o.boltzmann},
        {"molecular", o.molecular},
        {"adjacent_alignment", o.molecular && o.adjacent_alignment},
        {"beads", o.beads},
        {"iterations", result.iterations},
        {"action", result.action},
        {"temperature", result.temperature},
        {"temperature_dynamics", result.temperature_dynamics},
        {"half_period", result.half_period},
        {"half_period_dynamics", result.half_period_dynamics},
        {"log_rate_over_reactant",
         o.beads ? nlohmann::json(result.log_rate_over_reactant)
                 : nlohmann::json(nullptr)},
        {"optimizer", o.projected_verlet ? "projected_verlet" : "fire"},
        {"replica_clock", o.interpolated_force_clock
                              ? "interpolated_force_verlet"
                              : "quadrature"},
        {"surface_call_unit", "configuration"},
        {"surface_calls", solverCalls},
        {"potential_calls", potentialCalls}}}};
  metadata["lineb"]["search_model"] = o.search_model;
#ifdef WITH_RGINSTANTON_SEARCH
  if (o.search_model == "gpridge") {
    metadata["lineb"]["search_counts"] = {
        {"training_evaluations", search.training_evaluations},
        {"training_rows", search.training_rows},
        {"audit_evaluations", search.audit_evaluations},
        {"model_fits", search.model_fits},
        {"model_predictions", search.model_predictions},
        {"proposal_iterations", search.proposal_iterations},
        {"accepted_proposals", search.accepted_proposals}};
  }
#endif
  if (o.interpolated_force_clock && turning.launch_image >= 0) {
    metadata["lineb"]["turning"] = {
        {"launch_image", turning.launch_image},
        {"path_arc_length", turning.path_arc_length},
        {"return_arc", turning.return_arc},
        {"max_cartesian_displacement_angstrom",
         turning.max_cartesian_displacement},
        {"return_energy_minus_target_eV", turning.energy_residual},
        {"return_energy_minus_opposite_image_eV",
         turning.endpoint_energy_difference}};
  }
  if (o.beads > 0) {
    metadata["lineb"]["hessian"] =
        o.interpolated_hessian ? "interpolated_images" : "beads";
    metadata["lineb"]["rate_calls"] = {
        {"curvature", rateDiagnostics.curvature_evaluations},
        {"bead", rateDiagnostics.bead_evaluations}};
    if (o.interpolated_hessian) {
      metadata["lineb"]["image_hessian_step_angstrom"] =
          rateDiagnostics.image_hessian_step;
    }
  }
  if (!provenance.rgpot_backend.empty()) {
    metadata["potential"] = {{"schema", "eon.rgpot.v1"},
                             {"provider", "rgpot"},
                             {"potential_type", provenance.rgpot_name},
                             {"kernel", "RgpotPot"},
                             {"backend", provenance.rgpot_backend},
                             {"revision", ""}};
    metadata["potential"]["linked_version"] = provenance.rgpot_version;
    if (!provenance.rgpot_engine_version.empty())
      metadata["potential"]["engine_version"] = provenance.rgpot_engine_version;
  }
  auto &spectrum = metadata["lineb"]["spectrum"];
  spectrum = nullptr;
  if (negativeModes >= 0 && retainedModes >= 0) {
    spectrum = {{"negative_modes", negativeModes}, {"modes", retainedModes}};
  }
  auto &providerResults = metadata["evaluation_counts"]["rgpot_results"];
  providerResults = nullptr;
#ifdef RGPOT_HAS_CACHE
  if (resultCache) {
    const auto end = cacheCounts();
    const auto delta = [](auto first, auto last) {
      return nlohmann::json{{"computed", last.computed - first.computed},
                            {"served", last.served - first.served}};
    };
    providerResults = delta(cacheAtStart, end);
    providerResults["scope"] = "job";
    providerResults["phases"] = {{"setup", delta(cacheAtStart, cacheAtSolve)},
                                 {"solve", delta(cacheAtSolve, cacheAtOutput)},
                                 {"output", delta(cacheAtOutput, end)}};
  }
#endif
  std::vector<std::string> files{resultsFile, pathFile};
  if (o.beads > 0) {
    const auto component = static_cast<size_t>(orbit.max_coordinate);
    const long atom = freeAtoms.at(component / 3);
    metadata["lineb"]["stationarity"] = {
        {"discretization", "ring_polymer"},
        {"max_abs_eV_per_angstrom", orbit.max_abs_residual},
        {"rms_eV_per_angstrom", orbit.rms_residual},
        {"max_bead", orbit.max_bead},
        {"max_atom_id", band.front()->getAtomIndex(atom)},
        {"max_axis", component % 3}};
    files.emplace_back("lineb-orbit.con");
    writeRateOrbit(files.back(), *band.front(), freeAtoms, orbitPositions,
                   orbitGradients, metadata);
  }
  const auto metadataJson = metadata.dump();
  for (size_t i = 0; i < metas.size(); ++i) {
    metas[i].neb_bead = i;
    metas[i].raw_json = metadataJson;
  }
  if (!io::io_ok(io::writeNebPath(pathFile, band, metas))) {
    throw std::runtime_error("lineb: cannot write " + pathFile);
  }

  auto env = JobResultEnvelope::fromMinimization(
      RunStatus::GOOD, params.potential_options().potential,
      pot->forceCallCounter.load(), true,
      band[band.size() / 2]->getPotentialEnergy());
  env.provenance = provenance;
  env.job_type = "lineb";
  env.extras.emplace_back("action", result.action);
  env.extras.emplace_back("half_period", result.half_period);
  env.extras.emplace_back("half_period_dynamics", result.half_period_dynamics);
  env.extras.emplace_back("temperature", result.temperature);
  env.extras.emplace_back("temperature_dynamics", result.temperature_dynamics);
  env.extras.emplace_back("log_rate_over_reactant",
                          result.log_rate_over_reactant);
  env.extras.emplace_back("iterations", static_cast<double>(result.iterations));
  env.extras.emplace_back("optimizer_calls",
                          static_cast<double>(result.optimizer_calls));
  env.extras.emplace_back("measure_calls",
                          static_cast<double>(result.measure_calls));
  env.extras.emplace_back("dynamics_calls",
                          static_cast<double>(result.dynamics_calls));
  env.extras.emplace_back("rate_calls", static_cast<double>(result.rate_calls));
  for (const auto &[phase, count] : solverCalls) {
    env.extras.emplace_back("surface_calls_" + phase,
                            static_cast<double>(count));
  }
  for (const auto &[phase, count] : potentialCalls) {
    env.extras.emplace_back("potential_calls_" + phase,
                            static_cast<double>(count));
  }
  env.extras.emplace_back("energy", o.energy);
  env.extras.emplace_back("beads", static_cast<double>(o.beads));
  env.extras.emplace_back("molecular", o.molecular ? 1.0 : 0.0);
  env.extras.emplace_back("n_images", static_cast<double>(band.size()));
  env.extras.emplace_back("n_free_atoms",
                          static_cast<double>(freeAtoms.size()));
  env.writeResultsDat(resultsFile);

  EONC_LOG_INFO(
      "[Lineb] action {:.6g}, T {:.4g} K (dynamics {:.4g} K), {} steps",
      result.action, result.temperature, result.temperature_dynamics,
      result.iterations);
  if (o.beads > 0) {
    if (const auto warning = linebModeWarning(negativeModes);
        !warning.empty()) {
      EONC_LOG_WARNING("{}", warning);
    }
  }

  return files;
#else
  return {};
#endif
}

} // namespace eonc
