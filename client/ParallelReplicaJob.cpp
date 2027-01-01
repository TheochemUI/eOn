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
#include "eon/ParallelReplicaJob.h"
#include "eon/BaseStructures.h"
#include "eon/BondBoost.h"
#include "eon/Dynamics.h"
#include "eon/ForceCallTimer.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include <stdexcept>

#include "eon/SafeMath.h"
#include <cmath>
#include <format>
#include <fstream>
#include <memory>

namespace eonc {

std::vector<std::string> ParallelReplicaJob::run() {
  reactant = std::make_shared<Matter>(pot, params);
  {
    const auto posIn =
        eonc::helpers::getRelevantFile(params.main_options().conFilename);
    if (!eonc::io::io_ok(reactant->con2matter(posIn))) {
      QUILL_LOG_CRITICAL(log, "Failed to load {}", posIn);
      throw std::runtime_error("failed to load " + posIn);
    }
  }
  static_cast<void>(runFromMatter(reactant));
  return returnFiles;
}

std::shared_ptr<Matter>
ParallelReplicaJob::runFromMatter(std::shared_ptr<Matter> initial) {
  if (!initial) {
    throw std::runtime_error("ParallelReplicaJob::runFromMatter: null Matter");
  }
  reactant = initial;
  reactant->setPotential(pot);

  QUILL_LOG_DEBUG(log, "[ParallelReplica] Minimizing initial position");
  reactant->relax();
  if (!eonc::io::io_ok(reactant->matter2con("reactant.con"))) {
    QUILL_LOG_ERROR(log, "Failed to write reactant.con");
  }

  auto trajectory = std::make_shared<Matter>(pot, params);
  *trajectory = *reactant;
  Dynamics dynamics(trajectory.get(), params);
  BondBoost bondBoost(trajectory.get(), params);

  BondBoost *bias = nullptr;
  if (params.hyperdynamics_options().bias_potential ==
      Hyperdynamics::BOND_BOOST) {
    bondBoost.initialize();
    trajectory->setBiasPotential(&bondBoost);
    bias = &bondBoost;
  }

  dephase(*trajectory, bias);

  int stateCheckInterval = static_cast<int>(
      std::floor(params.parallel_replica_options().state_check_interval /
                     params.dynamics_options().time_step +
                 0.5));
  int recordInterval = static_cast<int>(
      std::floor(params.parallel_replica_options().record_interval /
                     params.dynamics_options().time_step +
                 0.5));
  if (stateCheckInterval < 1)
    stateCheckInterval = 1;
  if (recordInterval < 1)
    recordInterval = 1;

  std::vector<std::shared_ptr<Matter>> mdSnapshots;
  std::vector<double> mdTimes;
  double transitionTime = 0;
  Matter transitionStructure(pot, params);
  size_t refineForceCalls = 0;

  double simulationTime = 0.0;
  if (params.hyperdynamics_options().bias_potential == Hyperdynamics::NONE) {
    QUILL_LOG_DEBUG(
        log, "[ParallelReplica] {:>8} {:>12} {:>10} {:>12} {:>12} {:>10}",
        "Step", "Time (s)", "KE", "PE", "TE", "KinT");
  } else {
    QUILL_LOG_DEBUG(
        log,
        "[ParallelReplica] {:>8} {:>12} {:>10} {:>10} {:>12} {:>12} {:>10}",
        "Step", "Time (s)", "Boost", "KE", "PE", "TE", "KinT");
  }

  for (int step = 1; step <= params.dynamics_options().steps; step++) {
    if (params.hyperdynamics_options().bias_potential ==
        Hyperdynamics::BOND_BOOST) {
      // oneStep() evaluates accelerations (and therefore boost()) more than
      // once. Advance the equilibration counter here, once per MD step, so
      // ParallelReplica and SafeHyper share the same rmd_time schedule.
      bondBoost.advance();
    }
    dynamics.oneStep();
    double boost = 1.0;
    if (params.hyperdynamics_options().bias_potential ==
        Hyperdynamics::BOND_BOOST) {
      double boostPotential = bondBoost.boost();
      double kB = params.constants().kB;
      boost = eonc::safemath::exp(boostPotential / kB /
                                  params.main_options().temperature);
      simulationTime += params.dynamics_options().time_step * boost;
    } else {
      simulationTime += params.dynamics_options().time_step;
    }

    double kinE = trajectory->getKineticEnergy();
    double potE = trajectory->getPotentialEnergy();
    double kinT = (2.0 * kinE / (trajectory->numberOfFreeAtoms() * 3) /
                   params.constants().kB);

    if (step % params.debug_options().write_movies_interval == 0) {
      if (params.hyperdynamics_options().bias_potential ==
          Hyperdynamics::NONE) {
        QUILL_LOG_DEBUG(log,
                        "[ParallelReplica] {:>8} {:>12.4e} {:>10.4f} "
                        "{:>12.4f} {:>12.4f} {:>10.2f}",
                        step,
                        simulationTime * params.constants().timeUnit * 1e-15,
                        kinE, potE, kinE + potE, kinT);
      } else {
        double boostPotential = bondBoost.boost();
        QUILL_LOG_DEBUG(
            log,
            "[ParallelReplica] {:>8} {:>12.4e} {:>10.3e} "
            "{:>10.4f} {:>12.4f} {:>12.4f} {:>10.2f}",
            step, simulationTime * params.constants().timeUnit * 1e-15, boost,
            kinE, potE + boostPotential, kinE + potE + boostPotential, kinT);
      }
    }

    // Snapshots for refinement
    if (step % recordInterval == 0 &&
        params.parallel_replica_options().refine_transition) {
      auto snap = std::make_shared<Matter>(pot, params);
      *snap = *trajectory;
      mdSnapshots.push_back(std::move(snap));
      mdTimes.push_back(simulationTime);
    }

    // Check for transition
    if (step % stateCheckInterval == 0 ||
        step == params.dynamics_options().steps) {
      QUILL_LOG_DEBUG(log, "[ParallelReplica] Checking for transition");

      Matter minimized(pot, params);
      minimized = *trajectory;
      minimized.relax();

      if (!minimized.compare(*reactant) && transitionTime == 0) {
        QUILL_LOG_DEBUG(log, "[ParallelReplica] Transition occurred");

        if (params.parallel_replica_options().refine_transition &&
            !mdSnapshots.empty() && !mdTimes.empty()) {
          QUILL_LOG_DEBUG(log, "[ParallelReplica] Refining transition time");
          // Include the detecting frame if it was not already recorded so
          // binary-search refinement never rewinds the product back into the
          // reactant basin when every earlier snapshot still relaxes to
          // reactant.
          if (mdTimes.back() < simulationTime) {
            auto detSnap = std::make_shared<Matter>(pot, params);
            *detSnap = *trajectory;
            mdSnapshots.push_back(std::move(detSnap));
            mdTimes.push_back(simulationTime);
          }
          int snapshotIndex;
          {
            eonc::ForceCallTimer timer(refineForceCalls, *pot);
            snapshotIndex = refineTransition(mdSnapshots);
          }
          if (snapshotIndex < 0)
            snapshotIndex = 0;
          if (snapshotIndex >= static_cast<int>(mdSnapshots.size()))
            snapshotIndex = static_cast<int>(mdSnapshots.size()) - 1;

          Matter refinedCheck(*mdSnapshots[static_cast<size_t>(snapshotIndex)]);
          refinedCheck.relax(true);
          if (!refinedCheck.compare(*reactant)) {
            transitionTime = mdTimes[static_cast<size_t>(snapshotIndex)];
            transitionStructure =
                *mdSnapshots[static_cast<size_t>(snapshotIndex)];
          } else {
            transitionStructure = *trajectory;
            transitionTime = simulationTime;
          }
        } else {
          transitionStructure = *trajectory;
          transitionTime = simulationTime;
        }
        QUILL_LOG_DEBUG(log, "[ParallelReplica] Transition time: {:.3e} s",
                        transitionTime * params.constants().timeUnit * 1e-15);
        // A run that keeps going after the transition keeps the bond boost
        // it started with; plain copy assignment would clear it.
        trajectory->assignKeepingBias(transitionStructure);
        // A false stop_after_transition keeps the remaining dynamics steps.
        if (params.parallel_replica_options().auto_stop) {
          break;
        }

      } else if (step + 1 == params.dynamics_options().steps &&
                 transitionTime == 0) {
        // Fake refinement to prevent force-call bias (only if snapshots exist)
        if (params.parallel_replica_options().refine_transition &&
            !mdSnapshots.empty()) {
          QUILL_LOG_DEBUG(
              log,
              "[ParallelReplica] Simulation ended without seeing a transition");
          QUILL_LOG_DEBUG(
              log, "[ParallelReplica] Refining anyways to prevent bias...");
          {
            eonc::ForceCallTimer timer(refineForceCalls, *pot);
            refineTransition(mdSnapshots, true);
          }
        }
        transitionStructure = *trajectory;
      }

      mdSnapshots.clear();
      mdTimes.clear();
    }
  }

  std::unique_ptr<Matter> product;
  if (transitionTime != 0) {
    int decorrelationSteps = static_cast<int>(
        std::floor(params.parallel_replica_options().corr_time /
                       params.dynamics_options().time_step +
                   0.5));
    if (decorrelationSteps < 0) {
      decorrelationSteps = 0;
    }
    QUILL_LOG_DEBUG(log, "[ParallelReplica] Decorrelating: {} steps",
                    decorrelationSteps);
    for (int dstep = 1; dstep <= decorrelationSteps; ++dstep) {
      dynamics.oneStep(dstep);
    }
    product = std::make_unique<Matter>(pot, params);
    *product = *trajectory;
    product->relax();
    if (!eonc::io::io_ok(product->matter2con("product.con"))) {
      QUILL_LOG_ERROR(log, "Failed to write product.con");
    }
  }

  // Write results
  std::string resultsFilename("results.dat");
  returnFiles.push_back(resultsFilename);
  {
    std::ofstream out(resultsFilename, std::ios::binary);
    if (out) {
      out << std::format(
          "{} potential_type\n",
          magic_enum::enum_name<PotType>(params.potential_options().potential));
      out << std::format("{} random_seed\n", params.main_options().randomSeed);
      out << std::format("{:f} potential_energy_reactant\n",
                         reactant->getPotentialEnergy());
      out << std::format("{} force_calls_refine\n", refineForceCalls);
      out << std::format("{} total_force_calls\n",
                         pot->forceCallCounter.load());

      if (transitionTime == 0) {
        out << "0 transition_found\n";
        out << std::format("{:e} simulation_time_s\n",
                           simulationTime * params.constants().timeUnit *
                               1.0e-15);
      } else {
        out << "1 transition_found\n";
        out << std::format("{:e} transition_time_s\n",
                           transitionTime * params.constants().timeUnit *
                               1.0e-15);
        out << std::format("{:e} correlation_time_s\n",
                           params.parallel_replica_options().corr_time *
                               params.constants().timeUnit * 1.0e-15);
        out << std::format("{:f} potential_energy_product\n",
                           product->getPotentialEnergy());
      }
      out << std::format("{:f} speedup\n",
                         simulationTime /
                             (params.dynamics_options().steps *
                              params.dynamics_options().time_step));
    }
  }

  // bondBoost is a stack local of this function and setBiasPotential does not
  // own it, so the trajectory must not carry the pointer past the return.
  // getBiasForces reads a null bias potential as zero bias, which is what a
  // Matter that is no longer being boosted means.
  trajectory->setBiasPotential(nullptr);

  return trajectory;
}

void ParallelReplicaJob::dephase(Matter &trajectory, BondBoost *bias) {
  Dynamics dynamics(&trajectory, params);
  // The boost object names this Matter. Attach it here, and reset the
  // trajectory with assignKeepingBias so each dephase loop keeps it.
  trajectory.setBiasPotential(bias);

  const double dt = params.dynamics_options().time_step;
  if (!(dt > 0.0)) {
    throw std::invalid_argument(
        "ParallelReplicaJob::dephase: time_step must be positive");
  }
  int dephaseSteps = static_cast<int>(
      std::floor(params.parallel_replica_options().dephase_time / dt + 0.5));
  if (dephaseSteps < 1)
    dephaseSteps = 1;
  const long maxLoops =
      std::max(1L, params.parallel_replica_options().dephase_loop_max);
  QUILL_LOG_DEBUG(log, "[ParallelReplica] Dephasing: {} steps (max {} loops)",
                  dephaseSteps, maxLoops);

  Matter initial(pot, params);
  initial = trajectory;

  for (long loop = 0; loop < maxLoops; ++loop) {
    trajectory.assignKeepingBias(initial);
    dynamics.setThermalVelocity();

    for (int step = 1; step <= dephaseSteps; step++) {
      dynamics.oneStep(step);
    }

    Matter minimized(pot, params);
    minimized = trajectory;
    minimized.relax();

    if (minimized.compare(*reactant)) {
      QUILL_LOG_DEBUG(log, "[ParallelReplica] Dephasing successful");
      return;
    }
    QUILL_LOG_DEBUG(
        log,
        "[ParallelReplica] Transition occured during dephasing; Restarting");
  }
  // Exhausted retries: keep last dephased trajectory rather than hang.
  QUILL_LOG_DEBUG(log,
                  "[ParallelReplica] Dephase loop max reached; continuing");
}

int ParallelReplicaJob::refineTransition(
    const std::vector<std::shared_ptr<Matter>> &snapshots, bool fake) {
  int lo = 0;
  int hi = static_cast<int>(snapshots.size()) - 1;

  while ((hi - lo) > 1) {
    int mid = lo + (hi - lo) / 2;
    Matter snapshot(*snapshots[mid]);
    snapshot.relax(true);

    bool stillReactant;
    if (!fake) {
      stillReactant = snapshot.compare(*reactant);
    } else {
      stillReactant = static_cast<bool>(eonc::rng::randomInt(0, 1));
    }

    if (stillReactant) {
      lo = mid;
    } else {
      hi = mid;
    }
  }

  return (lo + hi) / 2 + 1;
}

} // namespace eonc
