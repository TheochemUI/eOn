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
#include "eon/NEBForceProjection.h"
#include "eon/HelperFunctions.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "eon/SafeMath.h"

namespace eonc::neb {

VectorXd computeTangent(const VectorXd &posDiffNext,
                        const VectorXd &posDiffPrev, double energy,
                        double energyPrev, double energyNext,
                        bool use_old_tangent) {
  VectorXd tangent;
  if (use_old_tangent) {
    tangent = posDiffNext;
  } else if (energyNext > energy && energy > energyPrev) {
    tangent = posDiffNext;
  } else if (energy > energyNext && energyPrev > energy) {
    tangent = posDiffPrev;
  } else {
    const double energyDiffPrev = energyPrev - energy;
    const double energyDiffNext = energyNext - energy;
    const double minDiffEnergy =
        std::min(std::abs(energyDiffPrev), std::abs(energyDiffNext));
    const double maxDiffEnergy =
        std::max(std::abs(energyDiffPrev), std::abs(energyDiffNext));
    if (energyDiffPrev > energyDiffNext) {
      tangent = posDiffNext * minDiffEnergy + posDiffPrev * maxDiffEnergy;
    } else {
      tangent = posDiffNext * maxDiffEnergy + posDiffPrev * minDiffEnergy;
    }
  }
  const double norm = tangent.norm();
  if (!(norm > 0.0)) {
    throw std::invalid_argument("NEB tangent has zero length");
  }
  return tangent / norm;
}

AtomMatrix forcePerp(const AtomMatrix &force, const AtomMatrix &tangent) {
  return force - matDot(force, tangent) * tangent;
}

VectorXd forcePerp(const VectorXd &force, const VectorXd &tangent) {
  return force - force.dot(tangent) * tangent;
}

AtomMatrix climbingImageForce(const AtomMatrix &force,
                              const AtomMatrix &tangent,
                              const AtomMatrix &forceDNEB) {
  return force - 2.0 * matDot(force, tangent) * tangent + forceDNEB;
}

AtomMatrix computeDNEB(const AtomMatrix &forceSpring, const AtomMatrix &tangent,
                       const AtomMatrix &fPerp, bool useSwitching) {
  AtomMatrix forceSpringPerp =
      forceSpring - matDot(forceSpring, tangent) * tangent;

  const double forceSpringPerpNorm = forceSpringPerp.norm();
  const double forcePerpNorm = fPerp.norm();

  if (forceSpringPerpNorm > 1e-10 && forcePerpNorm > 1e-10) {
    AtomMatrix forcePerpNormalized = fPerp / forcePerpNorm;
    AtomMatrix dneb =
        forceSpringPerp -
        matDot(forceSpringPerp, forcePerpNormalized) * forcePerpNormalized;

    if (useSwitching) {
      double switching = 2.0 / eonc::helpers::pi *
                         eonc::safemath::atan(forcePerpNorm * forcePerpNorm /
                                   (forceSpringPerpNorm * forceSpringPerpNorm));
      dneb *= switching;
    }
    return dneb;
  }

  return AtomMatrix::Zero(tangent.rows(), tangent.cols());
}

void constrainForce(AtomMatrix &force, const AtomMatrix &free) {
  force.array() *= free.array();
  if (force.rows() < 2) {
    return;
  }
  for (int axis = 0; axis < 3; ++axis) {
    if (free.col(axis).minCoeff() > 0.5) {
      force.col(axis).array() -= force.col(axis).mean();
    }
  }
}

} // namespace eonc::neb
