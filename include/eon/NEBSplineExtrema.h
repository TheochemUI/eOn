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
#pragma once

#include "ConFileIO.h"
#include "Eigen.h"
#include "EigenmodeStrategy.h"
#include "EonLogger.h"
#include "Matter.h"
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <readcon-core.hpp>
#include <string>
#include <vector>

namespace eonc::tunneling {
struct BandWalls;
}

namespace eonc::neb {

struct SolidStatePath;

struct ExtremaResult {
  long numExtrema{0};
  std::vector<double> positions;
  std::vector<double> energies;
  std::vector<double> curvatures;
};

/// The energy that the profile of the band shows for one image. A solid-state
/// band under pressure shows its enthalpy. `solid` is null for a band with a
/// fixed cell, here and in every function below.
[[nodiscard]] double
bandEnergy(const std::vector<std::shared_ptr<Matter>> &path, long imageIndex,
           const SolidStatePath *solid);

/// Force along the band on one image. `atomicTangent` is the unit tangent of
/// a band with a fixed cell, and the atomic block of the joint unit tangent
/// of a solid-state band.
[[nodiscard]] double
bandParallelForce(const std::vector<std::shared_ptr<Matter>> &path,
                  long numImages, long imageIndex,
                  const AtomMatrix &atomicTangent, const SolidStatePath *solid);

/// Find extrema along the MEP using cubic spline interpolation.
ExtremaResult
findSplineExtrema(const std::vector<std::shared_ptr<Matter>> &path,
                  const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
                  long numImages, const SolidStatePath *solid = nullptr);

/// Structure at a fractional image index inside the path. On a solid-state
/// band the cell is interpolated with the atoms.
[[nodiscard]] Matter
interpolatedPeakImage(const std::vector<std::shared_ptr<Matter>> &path,
                      double posFraction);

/// Unit tangent at a fractional image index. End intervals use the geometric
/// endpoint displacement because stored endpoint tangents stay zero.
[[nodiscard]] AtomMatrix
interpolatedPeakMode(const std::vector<std::shared_ptr<Matter>> &path,
                     const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
                     long numImages, double posFraction);

/// Print NEB image data to log and optionally to file.
void printImageData(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, bool writeToFile, size_t idx,
    eonc::log::Scoped log,
    double referenceEnergy = std::numeric_limits<double>::quiet_NaN(),
    const SolidStatePath *solid = nullptr);

/// Build stamped ConFrames for a NEB band (same metadata as writePathCon).
/// Empty on invalid path size. Does not write to disk.
/// `referenceEnergy` is the energy relative energies are measured from; NaN
/// means path[0]. A zoomed band passes its original reactant energy, since
/// zoom moves path[0] to the start of its window. `walls` are the outer
/// walls tunneling::bandWalls sampled past both minima; without them the
/// one-dimensional levels continue each well by its fit.
[[nodiscard]] std::vector<readcon::ConFrame> pathToConFrames(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues,
    std::optional<size_t> bandIndex = std::nullopt,
    double referenceEnergy = std::numeric_limits<double>::quiet_NaN(),
    const std::vector<double> *quantumFreeEnergy = nullptr,
    const eonc::tunneling::BandWalls *walls = nullptr,
    const SolidStatePath *solid = nullptr);

/// Write a NEB band as a multi-frame .con via readcon ConFrameBuilder::clone().
[[nodiscard]] eonc::io::IoStatus writePathCon(
    const std::vector<std::shared_ptr<Matter>> &path,
    const std::vector<std::shared_ptr<AtomMatrix>> &tangent,
    const std::vector<std::shared_ptr<EigenmodeStrategy>> &eigenmode_solvers,
    long numImages, bool estimateEigenvalues, std::string filename,
    std::optional<size_t> bandIndex = std::nullopt,
    double referenceEnergy = std::numeric_limits<double>::quiet_NaN(),
    const std::vector<double> *quantumFreeEnergy = nullptr,
    const eonc::tunneling::BandWalls *walls = nullptr,
    const SolidStatePath *solid = nullptr);

} // namespace eonc::neb
