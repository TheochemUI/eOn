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
#include "eon/NEBSplineExtrema.h"
#include "eon/ConFileIO.h"
#include "eon/NEBInitialPaths.hpp"
#include "eon/SolidStateNEB.h"
#include "eon/Tunneling.h"
#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <limits>

namespace fs = std::filesystem;

namespace eonc::neb {

namespace {

void normalizeOrZero(AtomMatrix &v) {
  const double n = v.norm();
  if (n > 1e-10) {
    v /= n;
  }
}

// Stored endpoint tangents are left at zero. The band direction there is the
// normalized minimum-image step to the neighboring image.
AtomMatrix
storedOrEndpointTangent(const std::vector<std::shared_ptr<Matter>> &path,
                        const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
                        long numImages, long imageIndex) {
  AtomMatrix tang;
  if (imageIndex == 0) {
    tang = path[0]->pbc(path[1]->getPositions() - path[0]->getPositions());
    normalizeOrZero(tang);
    return tang;
  }
  if (imageIndex == numImages + 1) {
    tang = path[numImages]->pbc(path[numImages + 1]->getPositions() -
                                path[numImages]->getPositions());
    normalizeOrZero(tang);
    return tang;
  }
  return *tangent[static_cast<size_t>(imageIndex)];
}

// NaN means path[0]; see pathToConFrames.
double referenceOrFirst(const std::vector<std::shared_ptr<Matter>> &path,
                        double referenceEnergy) {
  return std::isnan(referenceEnergy) ? path[0]->getPotentialEnergy()
                                     : referenceEnergy;
}

eonc::io::ConFrameMetadata neb_frame_metadata(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, long imageIndex,
    double reactionCoordinate, std::optional<size_t> bandIndex,
    double referenceEnergy) {
  AtomMatrix tang;
  if (imageIndex == 0) {
    tang = path[0]->pbc(path[1]->getPositions() - path[0]->getPositions());
  } else if (imageIndex == numImages + 1) {
    tang = path[numImages]->pbc(path[numImages + 1]->getPositions() -
                                path[numImages]->getPositions());
  } else {
    tang = *tangent[imageIndex];
  }
  normalizeOrZero(tang);

  const double reference_energy = referenceOrFirst(path, referenceEnergy);
  const double absolute_energy = path[imageIndex]->getPotentialEnergy();
  const double relative_energy = absolute_energy - reference_energy;
  const double parallel_force = matDot(path[imageIndex]->getForces(), tang);

  eonc::io::ConFrameMetadata metadata;
  metadata.frame_index = static_cast<uint64_t>(imageIndex);
  metadata.energy = absolute_energy;
  metadata.neb_bead = static_cast<uint64_t>(imageIndex);
  if (bandIndex) {
    metadata.neb_band = static_cast<uint64_t>(*bandIndex);
  }
  metadata.scalars.push_back({"reaction_coordinate", reactionCoordinate});
  metadata.scalars.push_back({"relative_energy", relative_energy});
  metadata.scalars.push_back({"parallel_force", parallel_force});

  if (estimateEigenvalues && imageIndex >= 0 &&
      imageIndex < static_cast<long>(eigenmode_solvers.size()) &&
      eigenmode_solvers[imageIndex]) {
    eonc::eigenmodeCompute(*eigenmode_solvers[imageIndex], path[imageIndex],
                           tang);
    metadata.scalars.push_back(
        {"lowest_eigenvalue",
         eonc::eigenmodeGetEigenvalue(*eigenmode_solvers[imageIndex])});
  }

  return metadata;
}

} // namespace

ExtremaResult
findSplineExtrema(const std::vector<std::shared_ptr<Matter>> &path,
                  const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
                  long numImages) {

  auto *log = eonc::log::get();

  // Calculate cubic parameters for each interval
  AtomMatrix tangentEndpoint;
  std::vector<double> a(numImages + 1), b(numImages + 1), c(numImages + 1),
      d(numImages + 1);
  double F1, F2, U1, U2, dist;

  for (long i = 0; i <= numImages; i++) {
    dist = path[i]->distanceTo(*path[i + 1]);
    if (i == 0) {
      tangentEndpoint =
          path[i]->pbc(path[1]->getPositions() - path[0]->getPositions());
      normalizeOrZero(tangentEndpoint);
      F1 = matDot(path[i]->getForces(), tangentEndpoint) * dist;
    } else {
      F1 = matDot(path[i]->getForces(), *tangent[i]) * dist;
    }
    if (i == numImages) {
      tangentEndpoint = path[i + 1]->pbc(path[numImages + 1]->getPositions() -
                                         path[numImages]->getPositions());
      normalizeOrZero(tangentEndpoint);
      F2 = matDot(path[i + 1]->getForces(), tangentEndpoint) * dist;
    } else {
      F2 = matDot(path[i + 1]->getForces(), *tangent[i + 1]) * dist;
    }
    U1 = path[i]->getPotentialEnergy();
    U2 = path[i + 1]->getPotentialEnergy();
    a[i] = U1;
    b[i] = -F1;
    c[i] = 3. * (U2 - U1) + 2. * F1 + F2;
    d[i] = -2. * (U2 - U1) - (F1 + F2);
  }

  ExtremaResult result;
  result.positions.resize(2 * (numImages + 1));
  result.energies.resize(2 * (numImages + 1));
  result.curvatures.resize(2 * (numImages + 1));

  double discriminant, f;

  for (long i = 0; i <= numImages; i++) {
    discriminant = c[i] * c[i] - 3.0 * b[i] * d[i];
    if (discriminant >= 0) {
      f = -1;

      // Quadratic case
      if ((d[i] == 0) && (c[i] != 0)) {
        f = (-b[i] / (2. * c[i]));
      }
      // Cubic case 1
      else if (d[i] != 0) {
        f = -(c[i] + std::sqrt(discriminant)) / (3. * d[i]);
      }
      if ((f >= 0) && (f <= 1)) {
        result.positions[result.numExtrema] = i + f;
        result.energies[result.numExtrema] =
            ((d[i] * f + c[i]) * f + b[i]) * f + a[i]; // Horner's method
        result.curvatures[result.numExtrema] = 6.0 * d[i] * f + 2 * c[i];
        result.numExtrema++;
      }
      // Cubic case 2. A zero cubic coefficient leaves f at the quadratic
      // root, and a zero discriminant is that same cubic root. Storing
      // either again doubles one stationary point.
      if (d[i] != 0 && discriminant != 0.0) {
        f = -(c[i] - std::sqrt(discriminant)) / (3. * d[i]);
      } else {
        f = -1;
      }
      if ((f >= 0) && (f <= 1)) {
        result.positions[result.numExtrema] = i + f;
        result.energies[result.numExtrema] =
            ((d[i] * f + c[i]) * f + b[i]) * f + a[i]; // Horner's method
        result.curvatures[result.numExtrema] = 6 * d[i] * f + 2 * c[i];
        result.numExtrema++;
      }
    }
  }

  QUILL_LOG_DEBUG(log, "Found {} extrema", result.numExtrema);
  QUILL_LOG_DEBUG(log, "Energy reference: {}", path[0]->getPotentialEnergy());
  for (long i = 0; i < result.numExtrema; i++) {
    QUILL_LOG_DEBUG(
        log, "extrema #{} at image position {} with energy {} and curvature {}",
        i + 1, result.positions[i],
        result.energies[i] - path[0]->getPotentialEnergy(),
        result.curvatures[i]);
  }

  return result;
}

Matter interpolatedPeakImage(const std::vector<std::shared_ptr<Matter>> &path,
                             double posFraction) {
  const auto left = static_cast<size_t>(std::floor(posFraction));
  const double fraction = posFraction - std::floor(posFraction);
  const Matter &from = *path.at(left);
  const Matter &to = *path.at(left + 1);
  if (from.getCell() != to.getCell()) {
    return interpolateSolidStateImage(from, to, fraction);
  }
  return eonc::helpers::neb_paths::interpolateImage(from, to, fraction);
}

AtomMatrix
interpolatedPeakMode(const std::vector<std::shared_ptr<Matter>> &path,
                     const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
                     long numImages, double posFraction) {
  const int nat = path.empty() ? 0 : path[0]->numberOfAtoms();
  const auto leftIdx = static_cast<long>(std::floor(posFraction));
  if (path.size() < 2 || leftIdx < 0 || leftIdx >= numImages + 1 ||
      leftIdx + 1 >= static_cast<long>(path.size())) {
    return AtomMatrix::Zero(nat, 3);
  }
  const double f = posFraction - static_cast<double>(leftIdx);
  AtomMatrix mode =
      (1.0 - f) * storedOrEndpointTangent(path, tangent, numImages, leftIdx) +
      f * storedOrEndpointTangent(path, tangent, numImages, leftIdx + 1);
  normalizeOrZero(mode);
  return mode;
}

void printImageData(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, bool writeToFile, size_t idx,
    eonc::log::Scoped log, double referenceEnergy) {

  double dist, distTotal = 0;
  AtomMatrix tangentStart =
      path[0]->pbc(path[1]->getPositions() - path[0]->getPositions());
  AtomMatrix tangentEnd = path[numImages]->pbc(
      path[numImages + 1]->getPositions() - path[numImages]->getPositions());
  AtomMatrix tang;
  std::string header;
  if (estimateEigenvalues) {
    header = std::format("{:>3s} {:>12s} {:>12s} {:>12s} {:>12s}", "img",
                         "rxn_coord", "energy", "f_para", "eigval");
  } else {
    header = std::format("{:>3s} {:>12s} {:>12s} {:>12s}", "img", "rxn_coord",
                         "energy", "f_para");
  }

  normalizeOrZero(tangentStart);
  normalizeOrZero(tangentEnd);

  std::ofstream fileLogger;
  if (writeToFile) {
    std::string neb_dat_fs;
    if (idx == std::numeric_limits<size_t>::max()) {
      neb_dat_fs = "neb.dat";
    } else {
      neb_dat_fs = std::format("neb_{:03}.dat", idx);
    }
    if (fs::exists(neb_dat_fs)) {
      fs::remove(neb_dat_fs);
    }
    fileLogger.open(neb_dat_fs);
    if (fileLogger.is_open()) {
      fileLogger << header << "\n";
    }
  }
  const double energy_reactant = referenceOrFirst(path, referenceEnergy);

  for (long i = 0; i <= numImages + 1; i++) {
    if (i == 0) {
      tang = tangentStart;
    } else if (i == numImages + 1) {
      tang = tangentEnd;
    } else {
      tang = *tangent[i];
    }

    if (i > 0) {
      dist = path[i]->distanceTo(*path[i - 1]);
      distTotal += dist;
    }

    double relative_energy = path[i]->getPotentialEnergy() - energy_reactant;
    double parallel_force = matDot(path[i]->getForces(), tang);

    if (estimateEigenvalues) {
      eonc::eigenmodeCompute(*eigenmode_solvers[i], path[i], tang);
      double lowest_eigenvalue =
          eonc::eigenmodeGetEigenvalue(*eigenmode_solvers[i]);
      if (fileLogger.is_open()) {
        fileLogger << std::format(
            "{:>3} {:>12.6f} {:>12.6f} {:>12.6f} {:>12.6f}\n", i, distTotal,
            relative_energy, parallel_force, lowest_eigenvalue);
      } else {
        QUILL_LOG_DEBUG(log, "{:>3} {:>12.6f} {:>12.6f} {:>12.6f} {:>12.6f}", i,
                        distTotal, relative_energy, parallel_force,
                        lowest_eigenvalue);
      }
    } else {
      if (fileLogger.is_open()) {
        fileLogger << std::format("{:>3} {:>12.6f} {:>12.6f} {:>12.6f}\n", i,
                                  distTotal, relative_energy, parallel_force);
      } else {
        QUILL_LOG_DEBUG(log, "{:>3} {:>12.6f} {:>12.6f} {:>12.6f}", i,
                        distTotal, relative_energy, parallel_force);
      }
    }
  }
}

std::vector<readcon::ConFrame> pathToConFrames(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, std::optional<size_t> bandIndex,
    double referenceEnergy, const std::vector<double> *quantumFreeEnergy,
    const eonc::tunneling::BandWalls *walls) {
  const size_t nframes = static_cast<size_t>(numImages) + 2;
  if (path.size() < nframes) {
    return {};
  }

  double distTotal = 0.0;
  std::vector<eonc::io::ConFrameMetadata> metas;
  metas.reserve(nframes);

  // The mass-weighted arc length rides beside the Cartesian one: it is the
  // coordinate a tunnelling integral along the band runs over. A structure
  // without masses leaves it out rather than failing the write.
  double distMw = 0.0;
  bool haveMw = true;
  for (long i = 0; i <= numImages + 1; i++) {
    if (i > 0) {
      distTotal += path[i]->distanceTo(*path[i - 1]);
      if (haveMw) {
        try {
          distMw +=
              eonc::tunneling::massWeightedDistance(*path[i - 1], *path[i]);
        } catch (const std::invalid_argument &) {
          haveMw = false;
        }
      }
    }
    metas.push_back(neb_frame_metadata(path, tangent, eigenmode_solvers,
                                       numImages, estimateEigenvalues, i,
                                       distTotal, bandIndex, referenceEnergy));
    if (haveMw) {
      metas.back().scalars.push_back({"reaction_coordinate_mw", distMw});
    }
  }
  // The band's one-dimensional tunnelling estimate goes on its first frame:
  // the well frequencies, the WKB action and the splitting a two-level-system
  // screen reads. Left out when an image has no mass or an end well is flat.
  if (haveMw && !metas.empty()) {
    try {
      std::vector<std::shared_ptr<Matter>> ends(
          path.begin(), path.begin() + static_cast<std::ptrdiff_t>(nframes));
      const auto split = eonc::tunneling::bandSplitting(
          ends, referenceOrFirst(path, referenceEnergy));
      auto &head = metas.front().scalars;
      head.push_back({"hbar_omega_reactant", split.hwReactant});
      head.push_back({"hbar_omega_product", split.hwProduct});
      head.push_back({"tunnel_action", split.action});
      head.push_back({"tunnel_splitting", split.delta0});
      head.push_back({"tunnel_asymmetry_zpe", split.asymmetry()});
      head.push_back({"tls_energy", split.tlsEnergy()});
      head.push_back({"tunnel_deep_wells", split.deepWells ? 1.0 : 0.0});
      // The same band solved exactly in one dimension: the energy of the
      // two-level system and its two parts.
      const auto profile = eonc::tunneling::bandProfile(
          ends, referenceOrFirst(path, referenceEnergy));
      const auto levels = eonc::tunneling::bandLevels(profile, walls);
      head.push_back({"tls_energy_dvr", levels.gap});
      head.push_back({"tunnel_asymmetry_dvr", levels.asymmetry});
      head.push_back({"tunnel_splitting_dvr", levels.delta0});
      head.push_back({"tunnel_wall_sampled", walls != nullptr ? 1.0 : 0.0});
      head.push_back({"tunnel_double_well",
                      eonc::tunneling::singleBarrier(profile) ? 1.0 : 0.0});
    } catch (const std::invalid_argument &) {
    }
  }
  if (quantumFreeEnergy != nullptr && quantumFreeEnergy->size() == nframes) {
    const double reactant = quantumFreeEnergy->front();
    const double barrier = *std::max_element(quantumFreeEnergy->begin(),
                                             quantumFreeEnergy->end()) -
                           reactant;
    for (size_t i = 0; i < nframes; ++i) {
      metas[i].scalars.push_back(
          {"quantum_free_energy", (*quantumFreeEnergy)[i]});
      metas[i].scalars.push_back({"zpe_corrected_barrier", barrier});
    }
  }

  std::vector<std::shared_ptr<Matter>> band(
      path.begin(), path.begin() + static_cast<std::ptrdiff_t>(nframes));
  return eonc::io::buildNebPathFrames(band, metas);
}

eonc::io::IoStatus writePathCon(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, std::string filename,
    std::optional<size_t> bandIndex, double referenceEnergy,
    const std::vector<double> *quantumFreeEnergy,
    const eonc::tunneling::BandWalls *walls) {
  auto frames = pathToConFrames(path, tangent, eigenmode_solvers, numImages,
                                estimateEigenvalues, bandIndex, referenceEnergy,
                                quantumFreeEnergy, walls);
  if (frames.empty()) {
    return eonc::io::IoStatus::InvalidArgument;
  }
  return eonc::io::writeConFrames(std::move(filename), frames);
}

} // namespace eonc::neb
