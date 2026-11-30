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

#ifdef WITH_SINST_LINEB
// -Dlineb_backend=spectral-instanton: the LI-NEB of spectral-instanton.
#include <spectral-instanton.h>
#undef WITH_RGSADDLE_LINEB
#elif defined(WITH_RGSADDLE_LINEB)
#include <rgsaddle.h>
#endif

#if defined(WITH_SINST_LINEB) || defined(WITH_RGSADDLE_LINEB)
#define EONC_HAS_LINEB 1
#endif

namespace eonc {

bool linebAvailable() {
#ifdef WITH_SINST_LINEB
  return sinst_abi_version() == SINST_ABI_VERSION;
#elif defined(WITH_RGSADDLE_LINEB)
  rgsaddle_version_t abi{};
  return rgsaddle_abi_stamp(&abi) == RGSADDLE_OK &&
         abi.major == RGSADDLE_ABI_MAJOR;
#else
  return false;
#endif
}

namespace {

#ifdef EONC_HAS_LINEB

struct LinebSurface {
  Matter *probe = nullptr;
  std::vector<long> freeAtoms;
  int64_t surfaceRows = 0;
  std::exception_ptr failure{};
};

/// Map `nImages` rows of free-atom positions into the full Matter and write
/// energy plus energy gradients (minus forces) for those atoms. Same sign
/// convention as XtsciIrc / Instanton.
void evaluateRows(LinebSurface &ctx, int64_t nImages, const double *positions,
                  double *energies, double *gradients) {
  const auto nFree = static_cast<int64_t>(ctx.freeAtoms.size());
  AtomMatrix pos = ctx.probe->getPositions();
  for (int64_t image = 0; image < nImages; ++image) {
    const double *xyz = positions + image * nFree * 3;
    for (int64_t a = 0; a < nFree; ++a) {
      const long atom = ctx.freeAtoms[static_cast<size_t>(a)];
      pos(atom, 0) = xyz[3 * a + 0];
      pos(atom, 1) = xyz[3 * a + 1];
      pos(atom, 2) = xyz[3 * a + 2];
    }
    ctx.probe->setPositions(pos);
    energies[image] = ctx.probe->getPotentialEnergy();
    if (gradients == nullptr) {
      continue;
    }
    const AtomMatrix forces = ctx.probe->getForces();
    double *grad = gradients + image * nFree * 3;
    for (int64_t a = 0; a < nFree; ++a) {
      const long atom = ctx.freeAtoms[static_cast<size_t>(a)];
      grad[3 * a + 0] = -forces(atom, 0);
      grad[3 * a + 1] = -forces(atom, 1);
      grad[3 * a + 2] = -forces(atom, 2);
    }
  }
  ctx.surfaceRows += nImages;
}

/// What either backend returns to the job: the optimized path, its
/// measured quantities, and the evaluation bookkeeping the outputs record.
struct LinebOutcome {
  std::vector<double> optimized;
  double action = std::numeric_limits<double>::quiet_NaN();
  double half_period = std::numeric_limits<double>::quiet_NaN();
  double half_period_dynamics = std::numeric_limits<double>::quiet_NaN();
  double temperature = std::numeric_limits<double>::quiet_NaN();
  double temperature_dynamics = std::numeric_limits<double>::quiet_NaN();
  double log_rate_over_reactant = std::numeric_limits<double>::quiet_NaN();
  /// Imaginary-time period of the replicas, when the backend reports it.
  /// The ring springs of the orbit residual are m (P / period)^2.
  std::optional<double> rate_period;
  int64_t iterations = 0;
  int64_t optimizer_calls = 0;
  int64_t measure_calls = 0;
  int64_t dynamics_calls = 0;
  int64_t rate_calls = 0;
  /// Surface rows by phase. When `callsComplete`, they must add up to every
  /// row the callback was sent.
  std::map<std::string, int64_t> solverCalls;
  bool callsComplete = false;
  std::optional<std::pair<int64_t, int64_t>> spectrum;
  std::optional<nlohmann::json> turning;
  std::optional<nlohmann::json> rateCalls;
  double imageHessianStep = std::numeric_limits<double>::quiet_NaN();
  bool hasOrbit = false;
  std::vector<double> orbitPositions;
  std::vector<double> orbitGradients;
  double orbitMaxAbs = std::numeric_limits<double>::quiet_NaN();
  double orbitRms = std::numeric_limits<double>::quiet_NaN();
  int64_t orbitMaxBead = -1;
  int64_t orbitMaxCoordinate = -1;
};

#endif // EONC_HAS_LINEB

#ifdef WITH_SINST_LINEB

int32_t sinstSurface(void *user, size_t n_geom, size_t n_dof, int32_t deriv,
                     int32_t, const double *xs, double *energy,
                     double *gradient, double *) {
  auto *ctx = static_cast<LinebSurface *>(user);
  if (ctx == nullptr || ctx->probe == nullptr ||
      n_dof != 3 * ctx->freeAtoms.size()) {
    return 1;
  }
  try {
    evaluateRows(*ctx, static_cast<int64_t>(n_geom), xs, energy,
                 deriv >= 1 ? gradient : nullptr);
    return 0;
  } catch (...) {
    ctx->failure = std::current_exception();
    return 1;
  }
}

[[noreturn]] void sinstFail(const std::string &call, sinst_status rc,
                            const LinebSurface &ctx) {
  std::string message =
      "lineb: " + call + ": " + sinst_status_message(static_cast<int32_t>(rc));
  const char *detail = sinst_last_error_message();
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

/// The search, its path and its rate through spectral-instanton's
/// `sinst_lineb_*` calls.
LinebOutcome solveSinst(const lineb_options_t &o, LinebSurface &ctx,
                        const std::vector<double> &positions,
                        const std::vector<double> &masses, size_t nImages) {
  if (o.adjacent_alignment && !o.molecular) {
    throw std::runtime_error(
        "lineb: adjacent_alignment requires molecular = true");
  }
  sinst_callback_surface description;
  sinst_callback_surface_init(&description);
  description.n_dof = 3 * ctx.freeAtoms.size();
  description.user_data = &ctx;
  description.evaluate = sinstSurface;
  sinst_surface *rawSurface = nullptr;
  if (const auto rc = sinst_surface_new_callback(&description, &rawSurface);
      rc != SINST_OK) {
    sinstFail("sinst_surface_new_callback", rc, ctx);
  }
  std::unique_ptr<sinst_surface, decltype(&sinst_surface_free)> surface(
      rawSurface, sinst_surface_free);

  sinst_lineb_config cfg;
  sinst_lineb_config_init(&cfg, o.opt_tol, o.perp_tol);
  cfg.spring = o.spring;
  cfg.endpoint_scale = o.endpoint_scale;
  cfg.endpoint_kappa = o.endpoint_kappa > 0.0 ? o.endpoint_kappa : 0.0;
  cfg.time_step = o.time_step;
  cfg.max_move = o.max_move;
  cfg.turning_width = o.turning_width;
  cfg.hbar = o.hbar;
  cfg.boltzmann = o.boltzmann;
  cfg.quadrature_pairs = o.quadrature_pairs;
  cfg.options =
      (o.linear_seed ? SINST_LINEB_LINEAR_SEED : 0u) |
      (o.endpoint_convergence ? SINST_LINEB_ENDPOINT_CONVERGENCE : 0u) |
      (o.projected_verlet ? SINST_LINEB_PROJECTED_VERLET : 0u) |
      (o.interpolated_force_clock ? SINST_LINEB_INTERPOLATED_FORCE_CLOCK : 0u);
  sinst_lineb_problem problem;
  sinst_lineb_problem_init(&problem);
  problem.n_images = nImages;
  problem.n_dof = 3 * ctx.freeAtoms.size();
  problem.positions = positions.data();
  problem.masses = masses.data();
  problem.mass_kind =
      o.molecular ? (o.adjacent_alignment ? SINST_LINEB_MASSES_MOLECULE_ADJACENT
                                          : SINST_LINEB_MASSES_MOLECULE)
                  : SINST_LINEB_MASSES_ATOMS;
  problem.energy = o.energy;
  problem.max_steps = o.max_steps;
  sinst_lineb *rawLineb = nullptr;
  if (const auto rc =
          sinst_lineb_solve(surface.get(), &cfg, &problem, &rawLineb);
      rc != SINST_OK) {
    sinstFail("sinst_lineb_solve", rc, ctx);
  }
  std::unique_ptr<sinst_lineb, decltype(&sinst_lineb_free)> lineb(
      rawLineb, sinst_lineb_free);
  sinst_lineb_summary summary;
  sinst_lineb_summary_init(&summary);
  sinst_lineb_summary_get(lineb.get(), &summary);
  if (summary.status != SINST_LINEB_CONVERGED) {
    std::string message =
        std::string("lineb: sinst_lineb_solve: ") +
        (summary.status == SINST_LINEB_STALLED ? "STALLED" : "not converged") +
        " after " + std::to_string(summary.iterations) + " steps (" +
        std::to_string(summary.steps_without_progress) +
        " without progress): nudged force " + std::to_string(summary.opt_max) +
        ", endpoint force " + std::to_string(summary.endpoint_max) +
        ", perpendicular force " + std::to_string(summary.perp_max);
    throw std::runtime_error(message);
  }
  if (summary.turning_ends != 1) {
    throw std::runtime_error(
        "lineb: an end of the measured path is off the turning surface: V - E "
        "= " +
        std::to_string(summary.endpoint_gap[0]) + ", " +
        std::to_string(summary.endpoint_gap[1]));
  }

  LinebOutcome out;
  out.optimized.resize(positions.size());
  sinst_lineb_positions(lineb.get(), out.optimized.data(),
                        out.optimized.size());
  out.action = summary.action;
  out.half_period = summary.half_period;
  out.half_period_dynamics = summary.half_period_dynamics;
  out.temperature = summary.temperature;
  out.temperature_dynamics = summary.temperature_dynamics;
  out.iterations = summary.iterations;
  out.optimizer_calls = summary.calls_optimizer;
  out.measure_calls = summary.calls_preparation + summary.calls_quadrature;
  out.dynamics_calls = summary.calls_dynamics;
  out.callsComplete = true;
  out.solverCalls = {{"seed", summary.calls_seed},
                     {"optimization", summary.calls_optimizer},
                     {"path_preparation", summary.calls_preparation},
                     {"quadrature", summary.calls_quadrature},
                     {"dynamics", summary.calls_dynamics},
                     {"rate", 0}};
  if (o.interpolated_force_clock && summary.turning_launch_image >= 0) {
    out.turning = nlohmann::json{
        {"launch_image", summary.turning_launch_image},
        {"path_arc_length", summary.turning_path_arc_length},
        {"return_arc", summary.turning_return_arc},
        {"max_cartesian_displacement_angstrom",
         summary.turning_max_cartesian_displacement},
        {"return_energy_minus_target_eV", summary.turning_energy_residual},
        {"return_energy_minus_opposite_image_eV",
         summary.turning_endpoint_energy_difference}};
  }
  if (o.beads == 0) {
    return out;
  }
  sinst_lineb_rate_options rateOptions;
  sinst_lineb_rate_options_init(&rateOptions);
  rateOptions.beads = o.beads;
  rateOptions.interpolated = o.interpolated_hessian ? 1 : 0;
  rateOptions.hessian_step = o.interpolated_hessian && o.image_hessian_step > 0
                                 ? o.image_hessian_step
                                 : 0.0;
  rateOptions.keep_orbit = 1;
  // A ring polymer without one negative mode is recorded, not refused, as
  // the rgsaddle path records it.
  rateOptions.require_first_order = 0;
  sinst_lineb_rate rate;
  sinst_lineb_rate_init(&rate);
  if (const auto rc = sinst_lineb_rate_compute(surface.get(), lineb.get(),
                                               &rateOptions, &rate);
      rc != SINST_OK) {
    sinstFail("sinst_lineb_rate_compute", rc, ctx);
  }
  out.log_rate_over_reactant = rate.log_rate_over_reactant;
  out.rate_period = rate.period;
  out.rate_calls = rate.evaluations;
  out.solverCalls["rate"] = rate.evaluations;
  out.spectrum = std::make_pair(rate.negative_modes, rate.modes);
  out.rateCalls = nlohmann::json{{"curvature", rate.curvature_evaluations},
                                 {"bead", rate.bead_evaluations}};
  out.imageHessianStep = rate.hessian_step_used;
  out.hasOrbit = rate.orbit_rows > 0;
  if (out.hasOrbit) {
    const auto n = static_cast<size_t>(rate.orbit_rows * rate.orbit_dof);
    out.orbitPositions.resize(n);
    out.orbitGradients.resize(n);
    sinst_lineb_orbit(lineb.get(), out.orbitPositions.data(),
                      out.orbitGradients.data(), n);
    out.orbitMaxAbs = rate.orbit_max_abs_residual;
    out.orbitRms = rate.orbit_rms_residual;
    out.orbitMaxBead = rate.orbit_max_bead;
    out.orbitMaxCoordinate = rate.orbit_max_coordinate;
  }
  return out;
}

#endif // WITH_SINST_LINEB

#ifdef WITH_RGSADDLE_LINEB

rgsaddle_status_t surfaceCallback(void *user, rgsaddle_surface_request_t *req) {
  auto *ctx = static_cast<LinebSurface *>(user);
  if (ctx == nullptr || ctx->probe == nullptr || req == nullptr ||
      req->positions == nullptr || req->energies == nullptr ||
      req->gradients == nullptr) {
    return RGSADDLE_SURFACE_FAILED;
  }
  if (req->n_atoms != static_cast<int64_t>(ctx->freeAtoms.size())) {
    return RGSADDLE_SHAPE;
  }
  const int64_t nImages =
      (req->flags & RGSADDLE_REQ_ONE_IMAGE) ? 1 : req->n_images;
  if (nImages < 1) {
    return RGSADDLE_SHAPE;
  }
  try {
    evaluateRows(*ctx, nImages, req->positions, req->energies, req->gradients);
    return RGSADDLE_OK;
  } catch (...) {
    ctx->failure = std::current_exception();
    return RGSADDLE_SURFACE_FAILED;
  }
}

/// The search, its path and its rate through rgsaddle's
/// `rgsaddle_lineb_*` calls.
LinebOutcome solveRgsaddle(const lineb_options_t &o, LinebSurface &ctx,
                           const std::vector<double> &positions,
                           const std::vector<double> &masses, size_t nImages) {
  LinebOutcome out;
  out.optimized.assign(positions.size(), 0.0);
  rgsaddle_lineb_config_t cfg{};
  const rgsaddle_status_t cfgRc =
      rgsaddle_lineb_config_default(o.opt_tol, o.perp_tol, &cfg);
  if (cfgRc != RGSADDLE_OK) {
    throw std::runtime_error(
        std::string("lineb: rgsaddle_lineb_config_default: ") +
        rgsaddle_status_name(cfgRc));
  }
  cfg.spring = o.spring;
  cfg.endpoint_scale = o.endpoint_scale;
  cfg.time_step = o.time_step;
  cfg.max_move = o.max_move;
  cfg.turning_width = o.turning_width;
  cfg.hbar = o.hbar;
  cfg.boltzmann = o.boltzmann;
  cfg.quadrature_pairs = o.quadrature_pairs;

  rgsaddle_lineb_result_t result{};
#ifndef WITH_RGSADDLE_LINEB_RATE
  if (o.interpolated_hessian) {
    throw std::runtime_error("lineb: interpolated_hessian requires "
                             "rgsaddle_lineb_solve_counted_rate");
  }
#endif
  if (o.adjacent_alignment && !o.molecular) {
    throw std::runtime_error(
        "lineb: adjacent_alignment requires molecular = true");
  }
#ifdef RGSADDLE_LINEB_MASSES_MOLECULE_ADJACENT
  const int32_t massMode =
      o.molecular
          ? (o.adjacent_alignment ? RGSADDLE_LINEB_MASSES_MOLECULE_ADJACENT
                                  : RGSADDLE_LINEB_MASSES_MOLECULE)
          : RGSADDLE_LINEB_MASSES_COORDINATES;
#else
  if (o.adjacent_alignment) {
    throw std::runtime_error("lineb: adjacent_alignment requires rgsaddle with "
                             "RGSADDLE_LINEB_MASSES_MOLECULE_ADJACENT");
  }
  const int32_t massMode = o.molecular ? 1 : 0;
#endif
#ifndef RGSADDLE_LINEB_INTERPOLATED_FORCE_CLOCK
  if (o.interpolated_force_clock) {
    throw std::runtime_error(
        "lineb: interpolated_force_clock requires rgsaddle with "
        "RGSADDLE_LINEB_INTERPOLATED_FORCE_CLOCK");
  }
#endif
#ifndef RGSADDLE_LINEB_PROJECTED_VERLET
  if (o.projected_verlet) {
    throw std::runtime_error("lineb: projected_verlet requires rgsaddle with "
                             "RGSADDLE_LINEB_PROJECTED_VERLET");
  }
#endif
#ifndef RGSADDLE_LINEB_LINEAR_SEED
  if (o.linear_seed || o.endpoint_convergence) {
    throw std::runtime_error("lineb: linear_seed and endpoint_convergence "
                             "require rgsaddle with fixed-energy seed options");
  }
#endif
#ifdef RGSADDLE_LINEB_LINEAR_SEED
  uint32_t options =
      (o.linear_seed ? RGSADDLE_LINEB_LINEAR_SEED : 0u) |
      (o.endpoint_convergence ? RGSADDLE_LINEB_ENDPOINT_CONVERGENCE : 0u);
#ifdef RGSADDLE_LINEB_PROJECTED_VERLET
  if (o.projected_verlet) {
    options |= RGSADDLE_LINEB_PROJECTED_VERLET;
  }
#endif
#ifdef RGSADDLE_LINEB_INTERPOLATED_FORCE_CLOCK
  if (o.interpolated_force_clock) {
    options |= RGSADDLE_LINEB_INTERPOLATED_FORCE_CLOCK;
  }
#endif
#ifdef WITH_RGSADDLE_LINEB_COUNTS
  rgsaddle_lineb_counts_t counts{};
#ifdef RGSADDLE_HAS_LINEB_RATE_DIAGNOSTICS
  int64_t negativeModes = -1;
  int64_t retainedModes = -1;
#ifdef WITH_RGSADDLE_LINEB_ORBIT
  const size_t width = 3 * ctx.freeAtoms.size();
  if (static_cast<size_t>(o.beads) > std::vector<double>().max_size() / width) {
    throw std::length_error("lineb: orbit exceeds addressable memory");
  }
  std::vector<double> orbitPositions(static_cast<size_t>(o.beads) * width);
  std::vector<double> orbitGradients(orbitPositions.size());
  rgsaddle_lineb_orbit_t orbit{};
  orbit.capacity = orbitPositions.size();
  orbit.positions = orbitPositions.data();
  orbit.gradients = orbitGradients.data();
#ifdef WITH_RGSADDLE_LINEB_TURNING
  rgsaddle_lineb_turning_t turning{};
  const auto solveRate = [&](auto fn, auto... rateOptions) {
    return fn(&cfg, static_cast<int64_t>(nImages),
              static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
              masses.data(), massMode, o.energy, o.max_steps, o.beads,
              surfaceCallback, &ctx, out.optimized.data(), &result,
              o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options,
              &counts, &negativeModes, &retainedModes,
              o.beads ? &orbit : nullptr, &turning, rateOptions...);
  };
#ifdef WITH_RGSADDLE_LINEB_RATE
  if (o.interpolated_hessian) {
    options |= RGSADDLE_LINEB_INTERPOLATED_HESSIAN;
  }
  rgsaddle_lineb_rate_diagnostics_t rateDiagnostics{};
  const auto rc =
      solveRate(rgsaddle_lineb_solve_counted_rate,
                o.image_hessian_step > 0 ? &o.image_hessian_step : nullptr,
                &rateDiagnostics);
#else
  const auto rc = solveRate(rgsaddle_lineb_solve_counted_turning);
#endif
#else
  const rgsaddle_status_t rc = rgsaddle_lineb_solve_counted_orbit(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result,
      o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options, &counts,
      &negativeModes, &retainedModes, o.beads ? &orbit : nullptr);
#endif
#else
  const rgsaddle_status_t rc = rgsaddle_lineb_solve_counted_diagnostics(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result,
      o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options, &counts,
      &negativeModes, &retainedModes);
#endif
#else
  const rgsaddle_status_t rc = rgsaddle_lineb_solve_counted(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result,
      o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options, &counts);
#endif
#else
  const rgsaddle_status_t rc = rgsaddle_lineb_solve_options(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result,
      o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr, options);
#endif
#elif defined(WITH_RGSADDLE_LINEB_KAPPA)
  const rgsaddle_status_t rc = rgsaddle_lineb_solve_with_kappa(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result,
      o.endpoint_kappa > 0.0 ? &o.endpoint_kappa : nullptr);
#else
  if (o.endpoint_kappa > 0.0) {
    throw std::runtime_error(
        "lineb: endpoint_kappa requires rgsaddle_lineb_solve_with_kappa");
  }
  const rgsaddle_status_t rc = rgsaddle_lineb_solve(
      &cfg, static_cast<int64_t>(nImages),
      static_cast<int64_t>(ctx.freeAtoms.size()), positions.data(),
      masses.data(), massMode, o.energy, o.max_steps, o.beads, surfaceCallback,
      &ctx, out.optimized.data(), &result);
#endif

  if (rc != RGSADDLE_OK) {
    std::string message =
        std::string("lineb: rgsaddle_lineb_solve: ") + rgsaddle_status_name(rc);
    const char *detail = rgsaddle_last_error();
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

  out.action = result.action;
  out.half_period = result.half_period;
  out.half_period_dynamics = result.half_period_dynamics;
  out.temperature = result.temperature;
  out.temperature_dynamics = result.temperature_dynamics;
  out.log_rate_over_reactant = result.log_rate_over_reactant;
  out.iterations = result.iterations;
  out.optimizer_calls = result.optimizer_calls;
  out.measure_calls = result.measure_calls;
  out.dynamics_calls = result.dynamics_calls;
  out.rate_calls = result.rate_calls;
#ifdef WITH_RGSADDLE_LINEB_COUNTS
  out.callsComplete = true;
  out.solverCalls = {{"seed", counts.seed},
                     {"optimization", counts.optimizer},
                     {"path_preparation", counts.preparation},
                     {"quadrature", counts.quadrature},
                     {"dynamics", counts.dynamics},
                     {"rate", counts.rate}};
#else
  out.solverCalls = {{"optimizer_reported", result.optimizer_calls},
                     {"measure_reported", result.measure_calls},
                     {"dynamics", result.dynamics_calls},
                     {"rate", result.rate_calls}};
#endif
#ifdef RGSADDLE_HAS_LINEB_RATE_DIAGNOSTICS
  if (negativeModes >= 0 && retainedModes >= 0) {
    out.spectrum = std::make_pair(negativeModes, retainedModes);
  }
#endif
#ifdef WITH_RGSADDLE_LINEB_TURNING
  if (o.interpolated_force_clock && turning.launch_image >= 0) {
    out.turning = nlohmann::json{
        {"launch_image", turning.launch_image},
        {"path_arc_length", turning.path_arc_length},
        {"return_arc", turning.return_arc},
        {"max_cartesian_displacement_angstrom",
         turning.max_cartesian_displacement},
        {"return_energy_minus_target_eV", turning.energy_residual},
        {"return_energy_minus_opposite_image_eV",
         turning.endpoint_energy_difference}};
  }
#endif
#ifdef WITH_RGSADDLE_LINEB_RATE
  if (o.beads > 0) {
    out.rateCalls =
        nlohmann::json{{"curvature", rateDiagnostics.curvature_evaluations},
                       {"bead", rateDiagnostics.bead_evaluations}};
    out.imageHessianStep = rateDiagnostics.image_hessian_step;
  }
#endif
#ifdef WITH_RGSADDLE_LINEB_ORBIT
  if (o.beads > 0) {
    out.hasOrbit = true;
    out.orbitPositions = std::move(orbitPositions);
    out.orbitGradients = std::move(orbitGradients);
    out.orbitMaxAbs = orbit.max_abs_residual;
    out.orbitRms = orbit.rms_residual;
    out.orbitMaxBead = orbit.max_bead;
    out.orbitMaxCoordinate = orbit.max_coordinate;
  }
#endif
  return out;
}

#endif // WITH_RGSADDLE_LINEB

#ifdef EONC_HAS_LINEB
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

#endif // EONC_HAS_LINEB

} // namespace

std::vector<std::string> LinebJob::run(void) {
  if (!linebAvailable()) {
    throw std::runtime_error(
        "lineb: needs -Dwith_rgsaddle=true against a rgsaddle that exports "
        "rgsaddle_lineb_solve (lineb C API), or -Dlineb_backend="
        "spectral-instanton");
  }

#ifdef EONC_HAS_LINEB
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

  Matter probe(*band.front());
  LinebSurface ctx{&probe, freeAtoms};

#ifdef RGPOT_HAS_CACHE
  const auto cacheAtSolve = cacheCounts();
#endif
  const auto solveStart = pot->forceCallCounter.load();
#ifdef WITH_SINST_LINEB
  const char *backend = "spectral-instanton";
  const LinebOutcome result =
      solveSinst(o, ctx, positions, masses, band.size());
#else
  const char *backend = "rgsaddle";
  const LinebOutcome result =
      solveRgsaddle(o, ctx, positions, masses, band.size());
#endif

#ifdef RGPOT_HAS_CACHE
  const auto cacheAtOutput = cacheCounts();
#endif
  const auto solveEnd = pot->forceCallCounter.load();
  unpackPositions(result.optimized, freeAtoms, band);

  const std::string pathFile = "lineb.con";
  const std::string resultsFile = "results.dat";
  std::vector<io::ConFrameMetadata> metas(band.size());
  for (size_t i = 0; i < band.size(); ++i) {
    metas[i].energy = band[i]->getPotentialEnergy();
  }
  std::map<std::string, int64_t> solverCalls = result.solverCalls;
  int64_t classified = 0;
  for (const auto &entry : solverCalls)
    classified += entry.second;
  if (result.callsComplete) {
    if (classified != ctx.surfaceRows)
      throw std::runtime_error("lineb: solver counts disagree with observed "
                               "configuration evaluations");
  } else {
    solverCalls.emplace("unclassified", ctx.surfaceRows - classified);
  }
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
        {"backend", backend},
        {"energy", o.energy},
        {"hbar", o.hbar},
        {"boltzmann", o.boltzmann},
        {"molecular", o.molecular},
        {"adjacent_alignment", o.adjacent_alignment},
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
  if (result.turning) {
    metadata["lineb"]["turning"] = *result.turning;
  }
  if (o.beads > 0) {
    metadata["lineb"]["hessian"] =
        o.interpolated_hessian ? "interpolated_images" : "beads";
    if (result.rate_period) {
      metadata["lineb"]["rate_period"] = *result.rate_period;
    }
    if (result.rateCalls) {
      metadata["lineb"]["rate_calls"] = *result.rateCalls;
      if (o.interpolated_hessian) {
        metadata["lineb"]["image_hessian_step_angstrom"] =
            result.imageHessianStep;
      }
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
  if (result.spectrum) {
    spectrum = {{"negative_modes", result.spectrum->first},
                {"modes", result.spectrum->second}};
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
  if (result.hasOrbit) {
    const auto component = static_cast<size_t>(result.orbitMaxCoordinate);
    const long atom = freeAtoms.at(component / 3);
    metadata["lineb"]["stationarity"] = {
        {"discretization", "ring_polymer"},
        {"max_abs_eV_per_angstrom", result.orbitMaxAbs},
        {"rms_eV_per_angstrom", result.orbitRms},
        {"max_bead", result.orbitMaxBead},
        {"max_atom_id", band.front()->getAtomIndex(atom)},
        {"max_axis", component % 3}};
    files.emplace_back("lineb-orbit.con");
    writeRateOrbit(files.back(), *band.front(), freeAtoms,
                   result.orbitPositions, result.orbitGradients, metadata);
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
      "[Lineb] {}: action {:.6g}, T {:.4g} K (dynamics {:.4g} K), {} steps",
      backend, result.action, result.temperature, result.temperature_dynamics,
      result.iterations);

  return files;
#else
  return {};
#endif
}

} // namespace eonc
