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
#include "BandSurface.h"

#include "eon/NudgedElasticBand.h"

#include "ForEachImage.h"

#include <cstddef>
#include <vector>

namespace eonc::neb {

std::vector<uint8_t> fixedAtomMask(const Matter &image) {
  std::vector<uint8_t> mask;
  if (image.numberOfFreeAtoms() == image.numberOfAtoms()) {
    return mask;
  }
  mask.reserve(static_cast<size_t>(image.numberOfAtoms()));
  for (long atom = 0; atom < image.numberOfAtoms(); ++atom) {
    mask.push_back(image.getFixed(atom) != 0 ? 1 : 0);
  }
  return mask;
}

void evaluateBandRows(NudgedElasticBand &neb, int64_t first, int64_t rows,
                      const std::function<void(int64_t)> &place,
                      double *energies, double *gradients, bool threads) {
  const auto dof = static_cast<Eigen::Index>(3) * neb.atoms;
  std::vector<Matter *> carried;
  std::vector<long> owners;
  carried.reserve(static_cast<size_t>(rows));
  owners.reserve(static_cast<size_t>(rows));
  for (int64_t r = 0; r < rows; ++r) {
    const auto i = static_cast<size_t>(first + r);
    carried.push_back(neb.path[i].get());
    owners.push_back(neb.imageOwner(i));
  }
  auto report = [&](int64_t r) {
    Matter &image = *carried[static_cast<size_t>(r)];
    energies[r] = image.getPotentialEnergy();
    const double *src = image.getForces().data();
    double *grad = gradients + r * dof;
    for (Eigen::Index k = 0; k < dof; ++k) {
      grad[k] = -src[k];
    }
  };
  Potential &pot = *carried.front()->getPotential();
  if (threads && rows > 1 && !pot.supportsBatchEvaluation() &&
      eonc::canComputeConcurrently(carried)) {
    // One pass on the image pool: each row is placed, evaluated and
    // read back on the thread that took it.
    eonc::forEachImage(static_cast<long>(rows), [&](long k) {
      const auto r = static_cast<int64_t>(k - 1);
      place(r);
      Matter &image = *carried[static_cast<size_t>(r)];
      if (image.needsForceUpdate()) {
        image.getForcesRaw();
      }
      report(r);
    });
    return;
  }
  for (int64_t r = 0; r < rows; ++r) {
    place(r);
  }
  // One batch for every carried image, so calculator groups or a
  // batched model take them together; otherwise in turn. Each image
  // carries its band identity, as in the classic update.
  eonc::evaluateTogether(pot, carried, false, owners);
  for (int64_t r = 0; r < rows; ++r) {
    report(r);
  }
}

} // namespace eonc::neb
