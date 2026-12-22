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

#include <cmath>

namespace eonc::neb {

AtomMatrix forcePerp(const AtomMatrix &force, const AtomMatrix &tangent) {
  return force - matDot(force, tangent) * tangent;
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
                         std::atan(forcePerpNorm * forcePerpNorm /
                                   (forceSpringPerpNorm * forceSpringPerpNorm));
      dneb *= switching;
    }
    return dneb;
  }

  return AtomMatrix::Zero(tangent.rows(), tangent.cols());
}

void zeroTranslation(AtomMatrix &projectedForce, int nFreeAtoms, int nAtoms) {
  if (nFreeAtoms == nAtoms && projectedForce.rows() > 1) {
    for (int j = 0; j <= 2; j++) {
      double translationMag = projectedForce.col(j).sum();
      int natoms = projectedForce.col(j).size();
      projectedForce.col(j).array() -=
          translationMag / static_cast<double>(natoms);
    }
  }
}

} // namespace eonc::neb
