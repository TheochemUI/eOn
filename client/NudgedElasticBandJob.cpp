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
#include "eon/NudgedElasticBandJob.h"
#include "eon/BaseStructures.h"
#include "eon/ConjugateGradients.h"
#include "eon/EonLogger.h"
#include "eon/JobResult.h"
#include "eon/NEBInitialPaths.hpp"
#include "eon/NEBSplineExtrema.h"
#include "eon/PotRegistry.h"
#include "eon/Potential.h"
#include "eon/QuantumFreeEnergy.h"
#include "eon/Tunneling.h"

#include <filesystem>
#include <format>
#include <fstream>
#include <stdexcept>

namespace eonc {

std::vector<std::string> NudgedElasticBandJob::run() {
  NudgedElasticBand::NEBStatus status;
  size_t f1;
  eonc::requirePrfoRefine(params);

  std::string reactantFilename = eonc::helpers::getRelevantFile("reactant.con");
  std::string productFilename = eonc::helpers::getRelevantFile("product.con");

  // TS interpolation: only when initializer is FILE (explicit path loading).
  // Previously, any ts.con in CWD would silently override SIDPP/IDPP paths.
  bool tsInterpolate = false;
  std::shared_ptr<Matter> transitionState = nullptr;
  if (params.neb_options().initialization.method == NEBInit::FILE &&
      std::filesystem::exists("ts.con")) {
    std::string transitionStateFilename =
        eonc::helpers::getRelevantFile("ts.con");
    transitionState = std::make_shared<Matter>(pot, params);
    tsInterpolate = true;
    if (!eonc::io::io_ok(
            transitionState->con2matter(transitionStateFilename))) {
      EONC_LOG_CRITICAL("Failed to load {}", transitionStateFilename);
      throw std::runtime_error("failed to load " + transitionStateFilename);
    }
  }

  auto initial = std::make_shared<Matter>(pot, params);
  auto final_state = std::make_shared<Matter>(pot, params);

  // When initializer=file and initial_path_in is set, endpoints are the first
  // and last frames of that list — do not require reactant.con / product.con
  // (issue #278; buggy endpoint files were still loaded and could crash).
  const bool usePathEndpoints =
      params.neb_options().initialization.method == NEBInit::FILE &&
      !params.neb_options().initialization.input_path.empty();

  if (usePathEndpoints) {
    const auto file_paths = eonc::helpers::neb_paths::readFilePaths(
        params.neb_options().initialization.input_path);
    if (file_paths.size() < 2) {
      throw std::runtime_error(
          "NEB initial_path_in must list at least two frames "
          "(reactant and product endpoints)");
    }
    if (!eonc::io::io_ok(initial->con2matter(file_paths.front().string()))) {
      EONC_LOG_CRITICAL("Failed to load NEB path reactant frame {}",
                        file_paths.front().string());
      throw std::runtime_error("failed to load NEB path reactant frame");
    }
    if (!eonc::io::io_ok(final_state->con2matter(file_paths.back().string()))) {
      EONC_LOG_CRITICAL("Failed to load NEB path product frame {}",
                        file_paths.back().string());
      throw std::runtime_error("failed to load NEB path product frame");
    }
    QUILL_LOG_INFO(m_log,
                   "NEB endpoints from initial path list (skipped {} / {})",
                   reactantFilename, productFilename);
  } else {
    if (!eonc::io::io_ok(initial->con2matter(reactantFilename))) {
      EONC_LOG_CRITICAL("Failed to load {}", reactantFilename);
      throw std::runtime_error("failed to load reactant.con");
    }
    if (!eonc::io::io_ok(final_state->con2matter(productFilename))) {
      EONC_LOG_CRITICAL("Failed to load {}", productFilename);
      throw std::runtime_error("failed to load product.con");
    }
  }

  eonc::helpers::neb_paths::requireSameAtomCount(*initial, *final_state,
                                                 "reactant and product");
  if (tsInterpolate) {
    eonc::helpers::neb_paths::requireSameAtomCount(*initial, *transitionState,
                                                   "reactant and ts.con");
  }

  // Endpoint minimization logic:
  // - If params.neb_options().endpoints.minimize is false: never minimize
  // endpoints.
  // - If params.neb_options().endpoints.minimize is true and
  // params.neb_options().initialization.input_path is empty: minimize
  // endpoints.
  // - If params.nebMinimEP is true and params.nebIpath is NOT empty:
  //     -> minimize endpoints only if params.nebMinimEPIpath is true.
  // Log what decision was made so users can see behavior.
  bool shouldMinimizeEndpoints = false;
  if (!params.neb_options().endpoints.minimize) {
    QUILL_LOG_DEBUG(m_log,
                    "minimize_endpoints == false: not minimizing endpoints.");
    shouldMinimizeEndpoints = false;
  } else {
    if (params.neb_options().initialization.input_path.empty()) {
      QUILL_LOG_DEBUG(m_log, "minimize_endpoints == true and nebIpath "
                             "empty: minimizing endpoints.");
      shouldMinimizeEndpoints = true;
    } else {
      // nebIpath provided: only minimize if neb_options.endpoints.use_path_file
      // explicitly allowed.
      if (params.neb_options().endpoints.use_path_file) {
        QUILL_LOG_DEBUG(
            m_log,
            "minimize_endpoints == true and nebIpath provided, but "
            "minimize_endpoints_for_ipath == true: minimizing endpoints.");
        shouldMinimizeEndpoints = true;
      } else {
        QUILL_LOG_DEBUG(
            m_log,
            "minimize_endpoints == true but nebIpath provided and "
            "minimize_endpoints_for_ipath == false: not minimizing endpoints.");
        shouldMinimizeEndpoints = false;
      }
    }
  }

  if (shouldMinimizeEndpoints) {
    QUILL_LOG_DEBUG(m_log, "Minimizing reactant");
    initial->relax(false, params.debug_options().write_movies,
                   params.main_options().checkpoint, "react_neb", "react_neb");
    QUILL_LOG_DEBUG(m_log, "Minimized reactant");
    QUILL_LOG_DEBUG(m_log, "Minimizing product");
    final_state->relax(false, params.debug_options().write_movies,
                       params.main_options().checkpoint, "prod_neb",
                       "prod_neb");
  }

  auto neb =
      std::make_unique<NudgedElasticBand>(initial, final_state, params, pot);

  if (tsInterpolate) {
    AtomMatrix reactantToTS = transitionState->pbc(
        transitionState->getPositions() - initial->getPositions());
    AtomMatrix TSToProduct = transitionState->pbc(
        final_state->getPositions() - transitionState->getPositions());
    for (int image = 1; image <= neb->numImages; image++) {
      int mid = neb->numImages / 2 + 1;
      if (image < mid) {
        double frac = static_cast<double>(image) / static_cast<double>(mid);
        neb->path[image]->setPositions(initial->getPositions() +
                                       frac * reactantToTS);
      } else if (image > mid) {
        double frac = static_cast<double>(image - mid) /
                      static_cast<double>(neb->numImages - mid + 1);
        neb->path[image]->setPositions(transitionState->getPositions() +
                                       frac * TSToProduct);
      } else if (image == mid) {
        neb->path[image]->setPositions(transitionState->getPositions());
      }
    }
  }

  f1 = pots().total_force_calls();
  status = neb->compute();
  fCallsNEB += pots().total_force_calls() - f1;

  if (status == NudgedElasticBand::NEBStatus::GOOD) {
    neb->printImageData();
    neb->findExtrema();
    if (params.saddle_search_options().prfo_refine.enabled) {
      refineClimbingImage(*neb);
    }
  }

  printEndState(status);
  saveData(status, neb.get());

  return returnFiles;
}

// The band is left as it converged; the refined saddle is a separate file.
void NudgedElasticBandJob::refineClimbingImage(NudgedElasticBand &neb) {
  if (neb.climbingImage <= 0) {
    QUILL_LOG_WARNING(m_log, "prfo_refine: the band has no climbing image");
    return;
  }
  const size_t before = pots().total_force_calls();
  const auto ci = static_cast<size_t>(neb.climbingImage);
  Matter saddle(*neb.path[ci]);
  const AtomMatrix &tangent = *neb.tangent[ci];
  const double curvature = eonc::modeCurvature(
      saddle, tangent, params.main_options().finiteDifference);
  if (curvature < 0.0) {
    refined_ = eonc::prfoRefineSaddle(saddle, tangent, curvature, params);
    const std::string refinedFilename("sp_refined.con");
    if (eonc::io::io_ok(saddle.matter2con(refinedFilename))) {
      returnFiles.push_back(refinedFilename);
    } else {
      QUILL_LOG_ERROR(m_log, "Failed to write {}", refinedFilename);
    }
  } else {
    QUILL_LOG_WARNING(m_log,
                      "prfo_refine: curvature {:.4f} along the climbing "
                      "image tangent is not negative, no refinement",
                      curvature);
  }
  fCallsRefine_ = pots().total_force_calls() - before;
}

void NudgedElasticBandJob::saveData(NudgedElasticBand::NEBStatus status,
                                    NudgedElasticBand *neb) {
  std::string resultsFilename("results.dat");
  returnFiles.push_back(resultsFilename);
  // The outer walls of both wells, for the one-dimensional tunnelling
  // levels written beside the band; sampled first, so the force calls they
  // take are in results.dat.
  std::optional<eonc::tunneling::BandWalls> walls;
  if (const long points = params.neb_options().tunnel_wall_points;
      points > 0 && neb->solidState()) {
    QUILL_LOG_WARNING(m_log, "No tunnelling walls for a solid-state band");
  } else if (points > 0 && status == NudgedElasticBand::NEBStatus::GOOD) {
    try {
      const std::vector<std::shared_ptr<Matter>> band(
          neb->path.begin(),
          neb->path.begin() + static_cast<std::ptrdiff_t>(neb->numImages + 2));
      walls = eonc::tunneling::bandWalls(band, neb->reactantEnergy, points);
    } catch (const std::invalid_argument &ex) {
      QUILL_LOG_WARNING(m_log, "No tunnelling walls for this band: {}",
                        ex.what());
    }
  }

  {
    auto env = JobResultEnvelope::fromMinimization(
        status == NudgedElasticBand::NEBStatus::GOOD
            ? RunStatus::GOOD
            : RunStatus::FAIL_MAX_ITERATIONS,
        params.potential_options().potential, pots().total_force_calls(), true,
        neb->reactantEnergy);
    env.provenance = provenanceForJob(params, pot.get());
    env.job_type = "neb";
    env.extras.emplace_back("force_calls_neb", static_cast<double>(fCallsNEB));
    env.extras.emplace_back("energy_reference", neb->reactantEnergy);
    env.extras.emplace_back("number_of_images",
                            static_cast<double>(neb->numImages));
    if (params.saddle_search_options().prfo_refine.enabled) {
      env.extras.emplace_back("force_calls_prfo_refine",
                              static_cast<double>(fCallsRefine_));
    }
    if (refined_) {
      env.extras.emplace_back("prfo_refine_converged",
                              refined_->converged ? 1.0 : 0.0);
      env.extras.emplace_back("prfo_refine_max_force", refined_->maxForce);
      env.extras.emplace_back("prfo_refine_energy",
                              refined_->energy - neb->reactantEnergy);
    }
    env.writeResultsDat(resultsFilename);
    std::ofstream out(resultsFilename, std::ios::binary | std::ios::app);
    if (!out) {
      QUILL_LOG_ERROR(m_log, "Failed to reopen {} for image keys",
                      resultsFilename);
      return;
    }

    for (long i = 0; i <= neb->numImages + 1; i++) {
      out << std::format(
          "{:f} image{}_energy\n",
          neb->path[i]->getPotentialEnergy() - neb->reactantEnergy, i);
      out << std::format("{:f} image{}_force\n",
                         neb->path[i]->getForces().norm(), i);
      double proj_norm = (i >= 1 && i <= neb->numImages)
                             ? neb->projectedForce[i]->norm()
                             : 0.0;
      out << std::format("{:f} image{}_projected_force\n", proj_norm, i);
    }

    long safeNumExtrema = std::min(
        neb->numExtrema, static_cast<long>(neb->extremumPosition.size()));
    out << std::format("{} number_of_extrema\n", safeNumExtrema);
    for (long i = 0; i < safeNumExtrema; i++) {
      out << std::format("{:f} extremum{}_position\n", neb->extremumPosition[i],
                         i);
      out << std::format("{:f} extremum{}_energy\n", neb->extremumEnergy[i], i);
    }
  }

  // Save the Full NEB Path
  std::string nebFilename("neb.con");
  returnFiles.push_back(nebFilename);
  std::vector<double> quantumFreeEnergy;
  const double quantumTemperature = params.neb_options().quantum_temperature;
  const std::vector<double> *quantumPtr = nullptr;
  if (quantumTemperature > 0.0) {
    quantumFreeEnergy = eonc::quantumFreeEnergies(neb->path, neb->tangent,
                                                  quantumTemperature, params);
    quantumPtr = &quantumFreeEnergy;
  }
  if (!eonc::io::io_ok(eonc::neb::writePathCon(
          neb->path, neb->tangent, neb->eigenmode_solvers, neb->numImages,
          params.debug_options().estimate_neb_eigenvalues, nebFilename,
          std::nullopt, neb->reactantEnergy, quantumPtr,
          walls ? &*walls : nullptr, neb->solidPath()))) {
    QUILL_LOG_ERROR(m_log, "Failed to write {}", nebFilename);
  }

  // Save Discrete Saddle Point (Highest Energy Image)
  std::string spFilename("sp.con");
  if (!eonc::io::io_ok(
          neb->path[neb->maxEnergyImage]->matter2con(spFilename))) {
    QUILL_LOG_ERROR(m_log, "Failed to write {}", spFilename);
  }
  returnFiles.push_back(spFilename);

  // Setup Dimer Configurations for Each Spline Peak
  if (params.neb_options().mmf_peaks.enabled && neb->numExtrema > 0) {
    int peakCount = 0;
    for (long i = 0; i < neb->numExtrema; i++) {
      // Filter 1: Only look at maxima (negative curvature)
      // Filter 2: Energy threshold (e.g., peak must be > 0.05 eV above
      // reactant)
      double relativeEnergy = neb->extremumEnergy[i] - neb->reactantEnergy;

      if (neb->extremumCurvature[i] < 0 &&
          relativeEnergy > params.neb_options().mmf_peaks.tolerance) {
        double posFraction = neb->extremumPosition[i];
        int leftIdx = static_cast<int>(std::floor(posFraction));

        if (leftIdx < 0 || leftIdx >= neb->numImages + 1)
          continue;

        // 1. Write Interpolated Position (.con)
        Matter peakPos =
            eonc::neb::interpolatedPeakImage(neb->path, posFraction);
        std::string peakPosFile = std::format("peak{:02d}_pos.con", peakCount);
        if (!eonc::io::io_ok(peakPos.matter2con(peakPosFile))) {
          QUILL_LOG_ERROR(m_log, "Failed to write {}", peakPosFile);
        }
        returnFiles.push_back(peakPosFile);

        // 2. Write Interpolated Tangent as standard mode.dat
        AtomMatrix peakMode = eonc::neb::interpolatedPeakMode(
            neb->path, neb->tangent, neb->numImages, posFraction);

        std::string peakModeFile =
            std::format("peak{:02d}_mode.dat", peakCount);
        {
          std::ofstream modeOut(peakModeFile);
          if (modeOut) {
            for (long row = 0; row < peakMode.rows(); ++row) {
              modeOut << std::format("{:.17g} {:.17g} {:.17g}\n",
                                     peakMode(row, 0), peakMode(row, 1),
                                     peakMode(row, 2));
            }
            returnFiles.push_back(peakModeFile);
          }
        }

        QUILL_LOG_INFO(
            m_log,
            "Generated MMF peak {:02d} at position {:.3f} (Energy: {:.3f} eV)",
            peakCount, posFraction, relativeEnergy);
        peakCount++;
      }
    }
  }

  returnFiles.push_back("neb.dat");
  neb->printImageData(true, std::numeric_limits<size_t>::max());
}

void NudgedElasticBandJob::printEndState(NudgedElasticBand::NEBStatus status) {
  QUILL_LOG_DEBUG(m_log, "Final state: ");
  if (status == NudgedElasticBand::NEBStatus::GOOD)
    QUILL_LOG_DEBUG(m_log, "Nudged elastic band, successful.");
  else if (status == NudgedElasticBand::NEBStatus::BAD_MAX_ITERATIONS)
    QUILL_LOG_DEBUG(m_log, "Nudged elastic band, too many iterations.");
  else
    QUILL_LOG_WARNING(m_log, "Unknown status: {}!", static_cast<int>(status));
  return;
}

} // namespace eonc
