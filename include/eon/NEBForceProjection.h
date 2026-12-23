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

#include "Eigen.h"
#include "Matter.h"

namespace eonc::neb {

/// Compute the perpendicular component of force relative to the tangent.
AtomMatrix forcePerp(const AtomMatrix &force, const AtomMatrix &tangent);

/// Compute the climbing image projected force.
/// F_CI = F - 2*(F.t)*t + forceDNEB
AtomMatrix climbingImageForce(const AtomMatrix &force,
                              const AtomMatrix &tangent,
                              const AtomMatrix &forceDNEB);

/// Compute the doubly-nudged elastic band perpendicular spring force.
/// useSwitching multiplies the remainder by (2/pi)*atan(|F_perp|^2 /
/// |F_spring_perp|^2).
AtomMatrix computeDNEB(const AtomMatrix &forceSpring, const AtomMatrix &tangent,
                       const AtomMatrix &forcePerp, bool useSwitching = true);

/// Zero the fixed coordinates of an image's force, then remove its mean along
/// every axis on which no atom is fixed: a rigid shift along such an axis
/// changes no energy. One atom alone keeps its force. `free` is
/// Matter::getFree(), 1 for a free coordinate and 0 for a fixed one.
void constrainForce(AtomMatrix &force, const AtomMatrix &free);

} // namespace eonc::neb
