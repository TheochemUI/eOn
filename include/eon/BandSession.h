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

namespace eonc {

/// A band whose projected force and stepper live in a library session. The
/// NEB loop drives one of these in place of an Optimizer; the Matter images
/// keep the positions and the potential evaluations.
class BandSession {
public:
  BandSession() = default;
  virtual ~BandSession() = default;

  BandSession(const BandSession &) = delete;
  BandSession &operator=(const BandSession &) = delete;

  /// Copy the current path into the session.
  virtual void syncFromPath() = 0;
  /// Drop stepper history after a host reparameterization.
  virtual void reset() = 0;
  /// Assemble the band force and take one stepper step.
  virtual void step(double maxMove) = 0;
};

} // namespace eonc
