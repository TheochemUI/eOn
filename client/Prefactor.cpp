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
#include "eon/Prefactor.h"
#include "eon/HelperFunctions.h"
#include "eon/Hessian.h"
#include "eon/PhysicalConstants.h"
#include "eon/SafeMath.h"

#include "eon/EonLogger.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <utility>
#include <vector>

#ifdef WITH_RGSADDLE
#include "RgsaddleStatus.h"
#endif

namespace eonc {

#if defined(WITH_RGSADDLE) && RGSADDLE_ABI_MINOR >= 80
namespace {

struct VineyardSurfaceCtx {
  Matter probe;
  VectorXi atoms;
  std::map<std::vector<double>, std::pair<double, std::vector<double>>> cache;
};

rgsaddle_status_t vineyardSurfaceCallback(void *user,
                                          rgsaddle_surface_request_t *req) {
  auto *ctx = static_cast<VineyardSurfaceCtx *>(user);
  if (ctx == nullptr || req == nullptr || req->positions == nullptr ||
      req->energies == nullptr || req->gradients == nullptr ||
      req->n_images != 1) {
    return RGSADDLE_SURFACE_FAILED;
  }
  const int64_t nActive = static_cast<int64_t>(ctx->atoms.size());
  if (req->n_atoms != nActive) {
    return RGSADDLE_SHAPE;
  }
  try {
    const size_t dof = static_cast<size_t>(3 * nActive);
    std::vector<double> key(req->positions, req->positions + dof);
    if (const auto it = ctx->cache.find(key); it != ctx->cache.end()) {
      req->energies[0] = it->second.first;
      std::copy(it->second.second.begin(), it->second.second.end(),
                req->gradients);
      return RGSADDLE_OK;
    }

    AtomMatrix pos = ctx->probe.getPositions();
    for (int64_t k = 0; k < nActive; ++k) {
      const long atom = ctx->atoms(static_cast<Eigen::Index>(k));
      pos(atom, 0) = req->positions[3 * k + 0];
      pos(atom, 1) = req->positions[3 * k + 1];
      pos(atom, 2) = req->positions[3 * k + 2];
    }
    ctx->probe.setPositions(pos);
    const double energy = ctx->probe.getPotentialEnergy();
    const AtomMatrix &forces = ctx->probe.getForces();
    if (!std::isfinite(energy) || !forces.allFinite()) {
      return RGSADDLE_NON_FINITE;
    }
    std::vector<double> grad(dof, 0.0);
    for (int64_t k = 0; k < nActive; ++k) {
      const long atom = ctx->atoms(static_cast<Eigen::Index>(k));
      grad[static_cast<size_t>(3 * k + 0)] = -forces(atom, 0);
      grad[static_cast<size_t>(3 * k + 1)] = -forces(atom, 1);
      grad[static_cast<size_t>(3 * k + 2)] = -forces(atom, 2);
    }
    req->energies[0] = energy;
    std::copy(grad.begin(), grad.end(), req->gradients);
    ctx->cache.emplace(std::move(key), std::make_pair(energy, std::move(grad)));
    return RGSADDLE_OK;
  } catch (...) {
    return RGSADDLE_SURFACE_FAILED;
  }
}

std::optional<int> tryRgsaddleVineyardPrefactors(const Parameters &parameters,
                                                 Matter *min1, Matter *saddle,
                                                 Matter *min2,
                                                 const VectorXi &atoms,
                                                 double &pref1, double &pref2) {
  if (parameters.prefactor_options().rate != eonc::Prefactor::RATE_HTST) {
    return std::nullopt;
  }
  rgsaddle_version_t stamp{};
  if (rgsaddle_abi_stamp(&stamp) != RGSADDLE_OK ||
      stamp.major != RGSADDLE_ABI_MAJOR || stamp.minor < 80) {
    return std::nullopt;
  }
  const FdScheme scheme = parseFdScheme(parameters.hessian_options().fd_scheme);
  if (scheme != FdScheme::OneSided && scheme != FdScheme::Central) {
    return std::nullopt;
  }
  if (!parameters.hessian_options().checkpoint_path.empty()) {
    return std::nullopt;
  }
  const double dr = parameters.main_options().finiteDifference;
  if (!(dr > 0.0) || !std::isfinite(dr)) {
    return std::nullopt;
  }
  const long nAtoms = saddle->numberOfAtoms();
  if (nAtoms < 1 || min1->numberOfAtoms() != nAtoms ||
      min2->numberOfAtoms() != nAtoms || atoms.size() == 0) {
    return std::nullopt;
  }
  auto pot = saddle->getPotential();
  if (!pot || min1->getPotential() != pot || min2->getPotential() != pot) {
    return std::nullopt;
  }
  // Keep cutoff-colored and batch-evaluated Hessians on the host path.
  if (pot->hessianRange() > 0.0 || pot->supportsBatchEvaluation()) {
    return std::nullopt;
  }
  if (min1->getPeriodic() != saddle->getPeriodic() ||
      min2->getPeriodic() != saddle->getPeriodic() ||
      min1->getCell() != saddle->getCell() ||
      min2->getCell() != saddle->getCell() ||
      min1->getAtomicNrs() != saddle->getAtomicNrs() ||
      min2->getAtomicNrs() != saddle->getAtomicNrs()) {
    return std::nullopt;
  }

  std::vector<uint8_t> isActive(static_cast<size_t>(nAtoms), 0);
  const int64_t nActive = static_cast<int64_t>(atoms.size());
  std::vector<double> masses(static_cast<size_t>(nActive), 0.0);
  for (int64_t k = 0; k < nActive; ++k) {
    const long atom = atoms(static_cast<Eigen::Index>(k));
    if (atom < 0 || atom >= nAtoms || isActive[static_cast<size_t>(atom)]) {
      return std::nullopt;
    }
    isActive[static_cast<size_t>(atom)] = 1;
    const double m = saddle->getMass(atom);
    if (!(m > 0.0) || !std::isfinite(m) || min1->getMass(atom) != m ||
        min2->getMass(atom) != m) {
      return std::nullopt;
    }
    masses[static_cast<size_t>(k)] = m;
  }

  // Non-active atoms must sit at identical coordinates and fixed masks across
  // all three stationary points so one probe Matter reproduces every force.
  const AtomMatrix pMin1 = min1->getPositions();
  const AtomMatrix pSad = saddle->getPositions();
  const AtomMatrix pMin2 = min2->getPositions();
  for (long i = 0; i < nAtoms; ++i) {
    if (min1->getFixedMask(i) != saddle->getFixedMask(i) ||
        min2->getFixedMask(i) != saddle->getFixedMask(i)) {
      return std::nullopt;
    }
    if (!isActive[static_cast<size_t>(i)]) {
      if (pMin1.row(i) != pSad.row(i) || pMin2.row(i) != pSad.row(i)) {
        return std::nullopt;
      }
    }
  }

  rgsaddle_vineyard_config_t cfg{};
  if (rgsaddle_vineyard_config_default(&cfg) != RGSADDLE_OK) {
    return std::nullopt;
  }
  cfg.step = dr;
  cfg.difference = (scheme == FdScheme::OneSided) ? RGSADDLE_DIFFERENCE_FORWARD
                                                  : RGSADDLE_DIFFERENCE_CENTRAL;
  const bool stripZeroModes =
      parameters.structure_comparison_options().check_rotation &&
      atoms.size() == nAtoms;
  if (stripZeroModes) {
    const double ztol = parameters.hessian_options().zero_freq_value;
    if (!(ztol > 0.0) || !std::isfinite(ztol)) {
      return std::nullopt;
    }
    cfg.positive_tol = ztol;
    cfg.negative_tol = ztol;
  } else {
    cfg.positive_tol = 0.0;
    cfg.negative_tol = std::numeric_limits<double>::min();
  }

  auto packActive = [&](const AtomMatrix &src) {
    std::vector<double> out(static_cast<size_t>(3 * nActive), 0.0);
    for (int64_t k = 0; k < nActive; ++k) {
      const long atom = atoms(static_cast<Eigen::Index>(k));
      out[static_cast<size_t>(3 * k + 0)] = src(atom, 0);
      out[static_cast<size_t>(3 * k + 1)] = src(atom, 1);
      out[static_cast<size_t>(3 * k + 2)] = src(atom, 2);
    }
    return out;
  };

  const std::vector<double> xMin1 = packActive(pMin1);
  const std::vector<double> xSad = packActive(pSad);
  const std::vector<double> xMin2 = packActive(pMin2);

  VineyardSurfaceCtx ctx{Matter(*saddle), atoms, {}};
  rgsaddle_vineyard_report_t rep1{};
  const rgsaddle_status_t rc1 =
      rgsaddle_vineyard_fd(&cfg, nActive, xMin1.data(), xSad.data(),
                           masses.data(), vineyardSurfaceCallback, &ctx, &rep1);
  if (rc1 != RGSADDLE_OK || !std::isfinite(rep1.prefactor_hz)) {
    EONC_LOG_DEBUG("[Prefactor] rgsaddle_vineyard_fd (min1->saddle) failed: {}",
                   rgsaddle_status_name(rc1));
    return -1;
  }
  rgsaddle_vineyard_report_t rep2{};
  const rgsaddle_status_t rc2 =
      rgsaddle_vineyard_fd(&cfg, nActive, xMin2.data(), xSad.data(),
                           masses.data(), vineyardSurfaceCallback, &ctx, &rep2);
  if (rc2 != RGSADDLE_OK || !std::isfinite(rep2.prefactor_hz)) {
    EONC_LOG_DEBUG("[Prefactor] rgsaddle_vineyard_fd (min2->saddle) failed: {}",
                   rgsaddle_status_name(rc2));
    return -1;
  }
  pref1 = rep1.prefactor_hz;
  pref2 = rep2.prefactor_hz;
  EONC_LOG_DEBUG(
      "[Prefactor] (rgsaddle) reactant to product prefactor: {:.3e}", pref1);
  EONC_LOG_DEBUG(
      "[Prefactor] (rgsaddle) product to reactant prefactor: {:.3e}", pref2);
  return 0;
}

} // namespace
#endif

int eonc::Prefactor::getPrefactors(const Parameters &parameters, Matter *min1,
                                   Matter *saddle, Matter *min2, double &pref1,
                                   double &pref2) {
  if (!min1 || !saddle || !min2) {
    EONC_LOG_ERROR("[Prefactor] null Matter");
    return -1;
  }
  VectorXd min1Freqs, saddleFreqs, min2Freqs;

  // determine which atoms moved in the process
  VectorXi atoms;

  if (parameters.prefactor_options().filter_scheme ==
      eonc::Prefactor::FILTER_FRACTION) {
    atoms = movedAtomsPct(parameters, min1, saddle, min2);
  } else {
    atoms = movedAtoms(parameters, min1, saddle, min2);
  }

  if (atoms.size() == 0) {
    EONC_LOG_ERROR("[Prefactor] no moved atoms");
    return -1;
  }

#if defined(WITH_RGSADDLE) && RGSADDLE_ABI_MINOR >= 80
  if (const auto delegated = tryRgsaddleVineyardPrefactors(
          parameters, min1, saddle, min2, atoms, pref1, pref2);
      delegated.has_value()) {
    return *delegated;
  }
#endif

  // calculate min1 frequencies
  Hessian hessian(parameters, min1);
  min1Freqs = hessian.getFreqs(min1, atoms);
  if (min1Freqs.size() == 0) {
    EONC_LOG_ERROR("[Prefactor] Bad hessian: min1");
    return -1;
  }
  // remove zero modes
  if (parameters.structure_comparison_options().check_rotation) {
    min1Freqs = hessian.removeZeroFreqs(min1Freqs);
  }

  // calculate saddle frequencies
  saddleFreqs = hessian.getFreqs(saddle, atoms);
  if (saddleFreqs.size() == 0) {
    EONC_LOG_ERROR("[Prefactor] Bad hessian: saddle");
    return -1;
  }
  // remove zero modes
  if (parameters.structure_comparison_options().check_rotation) {
    saddleFreqs = hessian.removeZeroFreqs(saddleFreqs);
  }

  // calculate min2 frequencies
  min2Freqs = hessian.getFreqs(min2, atoms);
  if (min2Freqs.size() == 0) {
    if (!parameters.main_options().quiet) {
      EONC_LOG_ERROR("[Prefactor] Bad hessian: min2");
    }
    return -1;
  }
  // remove zero modes
  if (parameters.structure_comparison_options().check_rotation) {
    min2Freqs = hessian.removeZeroFreqs(min2Freqs);
  }

  // Both minima must match the saddle Hessian length.
  if ((min1Freqs.size() != saddleFreqs.size()) ||
      (min2Freqs.size() != saddleFreqs.size())) {
    if (!parameters.main_options().quiet) {
      EONC_LOG_ERROR("[Prefactor] Bad prefactor: Hessian sizes do not match");
    }
    return -1;
  }

  logFreqs(min1Freqs, "minimum 1");
  logFreqs(saddleFreqs, "saddle");
  logFreqs(min2Freqs, "minimum 2");

  // check for correct number of negative modes
  // Bound each loop by its own vector: removeZeroFreqs returns a shorter
  // vector than the 3N it was handed, and each of the three is shrunk by a
  // separate call.
  int numNegFreq = 0;
  for (int i = 0; i < min1Freqs.size(); i++) {
    if (min1Freqs(i) < 0) {
      EONC_LOG_DEBUG("[Prefactor] min1 had negative mode of {}", min1Freqs(i));
      numNegFreq++;
    }
  }
  if (numNegFreq != 0) {
    EONC_LOG_DEBUG("[Prefactor] Error: {} negative modes at min1", numNegFreq);
    return -1;
  }

  numNegFreq = 0;
  for (int i = 0; i < saddleFreqs.size(); i++) {
    if (saddleFreqs(i) < 0) {
      numNegFreq++;
    }
  }
  if (numNegFreq != 1) {
    EONC_LOG_DEBUG("Error: {} negative modes at saddle", numNegFreq);
    return -1;
  }

  numNegFreq = 0;
  for (int i = 0; i < min2Freqs.size(); i++) {
    if (min2Freqs(i) < 0) {
      numNegFreq++;
    }
  }
  if (numNegFreq != 0) {
    EONC_LOG_DEBUG("Error: {} negative modes at min2", numNegFreq);
    return -1;
  }

  // calculate the prefactors
  pref1 = 1.0;
  pref2 = 1.0;

  constexpr double timeUnitS = eonc::constants::kTimeUnitFs * 1.0e-15;
  if (parameters.prefactor_options().rate == eonc::Prefactor::RATE_HTST) {

    // products are calculated this way in order to avoid overflow
    for (int i = 0; i < saddleFreqs.size(); i++) {
      pref1 *= min1Freqs[i];
      pref2 *= min2Freqs[i];
      if (saddleFreqs[i] > 0) {
        pref1 /= saddleFreqs[i];
        pref2 /= saddleFreqs[i];
      }
    }
    pref1 = std::sqrt(pref1) / (2 * eonc::helpers::pi * timeUnitS);
    pref2 = std::sqrt(pref2) / (2 * eonc::helpers::pi * timeUnitS);
  } else if (parameters.prefactor_options().rate ==
             eonc::Prefactor::RATE_QQHTST) {
    const double kB_T = parameters.main_options().temperature *
                        eonc::constants::kBoltzmannEvPerK; // eV
    const double h_bar = eonc::constants::kHbarEvS;        // eV*s
    const double h = eonc::constants::kPlanckEvS;          // eV*s
    const double temp = (h_bar / (2.0 * kB_T));

    // (kB T / h) prod 2 sinh(minimum) / prod 2 sinh(saddle), as a sum of
    // logarithms. A sinh above an argument of 710 is infinite.
    auto lnTwoSinh = [temp, timeUnitS](double eigenvalue) {
      return safemath::log_two_sinh(temp * (std::sqrt(eigenvalue) / timeUnitS));
    };
    double lnPref1 = std::log(kB_T / h);
    double lnPref2 = lnPref1;
    for (int i = 0; i < min1Freqs.size(); i++) {
      lnPref1 += lnTwoSinh(min1Freqs[i]);
      lnPref2 += lnTwoSinh(min2Freqs[i]);
      if (saddleFreqs[i] > 0) {
        const double saddleTerm = lnTwoSinh(saddleFreqs[i]);
        lnPref1 -= saddleTerm;
        lnPref2 -= saddleTerm;
      }
    }
    pref1 = std::exp(lnPref1);
    pref2 = std::exp(lnPref2);
  }
  EONC_LOG_DEBUG("[Prefactor] reactant to product prefactor: {:.3e}", pref1);
  EONC_LOG_DEBUG("[Prefactor] product to reactant prefactor: {:.3e}", pref2);
  return 0;
}

void eonc::Prefactor::logFreqs(const VectorXd &freqs, const char *name) {
  std::ofstream outFile("freqs.dat", std::ios::app);
  if (!outFile.is_open())
    return;

  outFile << std::format("[Prefactor] Frequencies at {}\n", name);
  for (int i = 0; i < freqs.size(); i++) {
    outFile << "\n" << std::format("{:10.6f} ", freqs(i));
    if ((i + 1) % 5 == 0) {
      outFile << "\n";
    }
  }
  outFile << "\n";
}

VectorXi eonc::Prefactor::movedAtoms(const Parameters &parameters, Matter *min1,
                                     Matter *saddle, Matter *min2) {
  long nAtoms = saddle->numberOfAtoms();

  VectorXi moved(nAtoms);
  moved.setConstant(-1);

  AtomMatrix diffMin1 =
      saddle->pbc(saddle->getPositions() - min1->getPositions());
  AtomMatrix diffMin2 =
      saddle->pbc(saddle->getPositions() - min2->getPositions());

  diffMin1.array() *= saddle->getFree().array();
  diffMin2.array() *= saddle->getFree().array();

  int nMoved = 0;
  for (int i = 0; i < nAtoms; i++) {
    if (min1->getFixed(i) || saddle->getFixed(i)) {
      continue;
    }
    if ((diffMin1.row(i).norm() >
         parameters.prefactor_options().min_displacement) ||
        (diffMin2.row(i).norm() >
         parameters.prefactor_options().min_displacement)) {
      // Avoid Eigen Array == scalar in boolean context (C++20 / Eigen 3.3
      // manylinux toolchains reject Array comparison as bool).
      if (std::find(moved.data(), moved.data() + nMoved, i) ==
          moved.data() + nMoved) {
        moved[nMoved] = i;
        nMoved++;
      }
      for (int j = 0; j < nAtoms; j++) {
        double diffRSaddle = saddle->distance(i, j);

        if (diffRSaddle < parameters.prefactor_options().within_radius &&
            (!min1->getFixed(j)) && (!saddle->getFixed(j))) {
          if (std::find(moved.data(), moved.data() + nMoved, j) ==
              moved.data() + nMoved) {
            moved[nMoved] = j;
            nMoved++;
          }
        }
      }
    }
  }
  return moved.head(nMoved);
}

VectorXi eonc::Prefactor::movedAtomsPct(const Parameters &parameters,
                                        Matter *min1, Matter *saddle,
                                        Matter *min2) {
  long nAtoms = saddle->numberOfAtoms();
  long nFree = 0;
  for (int i = 0; i < nAtoms; i++) {
    if (!min1->getFixed(i) && !saddle->getFixed(i)) {
      nFree++;
    }
  }

  VectorXi moved(nAtoms);
  moved.setConstant(-1);

  AtomMatrix diffMin1 =
      saddle->pbc(saddle->getPositions() - min1->getPositions());
  AtomMatrix diffMin2 =
      saddle->pbc(saddle->getPositions() - min2->getPositions());

  diffMin1.array() *= saddle->getFree().array();
  diffMin2.array() *= saddle->getFree().array();

  VectorXd diff(nAtoms);
  diff.setConstant(0.0);

  QUILL_LOG_DEBUG(
      eonc::log::get(),
      "[Prefactor] including all atoms that make up {:.3f}% of the motion",
      parameters.prefactor_options().filter_fraction * 100);
  double sum = 0.0;
  int mini = 0;
  for (int i = 0; i < nAtoms; i++) {
    if (min1->getFixed(i) || saddle->getFixed(i)) {
      continue;
    }
    diff[i] = std::max(diffMin1.row(i).norm(), diffMin2.row(i).norm());
    sum += diff[i];
    if (diff[i] <= diff[mini]) {
      mini = i;
    }
  }

  EONC_LOG_DEBUG("[Prefactor] sum of atom distances moved {:.4f}", sum);
  EONC_LOG_DEBUG("[Prefactor] max moved atom distance: {:.4f}",
                 diff.maxCoeff());

  int nMoved = 0;
  double d = 0.0;
  while (nMoved < nFree &&
         (sum <= 0.0 ||
          d / sum < parameters.prefactor_options().filter_fraction)) {
    int maxi = -1;
    for (int i = 0; i < nAtoms; i++) {
      if (min1->getFixed(i) || saddle->getFixed(i)) {
        continue;
      }
      if (std::find(moved.data(), moved.data() + nMoved, i) !=
          moved.data() + nMoved) {
        continue;
      }
      if (maxi < 0 || diff[i] >= diff[maxi]) {
        maxi = i;
      }
    }
    if (maxi < 0) {
      break;
    }
    moved[nMoved] = maxi;
    nMoved++;
    d += diff[maxi];
  }

  int totalAtoms = nMoved;
  for (int i = 0; i < nMoved; i++) {
    for (int j = 0; j < nAtoms; j++) {
      if (moved[i] == j)
        continue;

      double diffRSaddle = saddle->distance(moved[i], j);

      if (diffRSaddle < parameters.prefactor_options().within_radius &&
          (!min1->getFixed(j)) && (!saddle->getFixed(j))) {

        if (std::find(moved.data(), moved.data() + totalAtoms, j) ==
            moved.data() + totalAtoms) {
          moved[totalAtoms++] = j;
        }
      }
    }
  }
  EONC_LOG_DEBUG("[Prefactor] including {} atoms in the hessian ({} moved + {} "
                 "neighbors)",
                 totalAtoms, nMoved, totalAtoms - nMoved);
  return moved.head(totalAtoms);
}

VectorXi eonc::Prefactor::allFreeAtoms(Matter *matter) {
  long nAtoms = matter->numberOfAtoms();

  VectorXi moved(nAtoms);
  moved.setConstant(-1);

  int nMoved = 0;
  for (int i = 0; i < nAtoms; i++) {
    if (!matter->getFixed(i)) {
      moved[nMoved] = i;
      nMoved++;
    }
  }
  return moved.head(nMoved);
}

} // namespace eonc
