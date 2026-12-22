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

#include "BandSession.h"
#include "Eigen.h"
#include "Parameters.h"

#include <cstdint>
#include <string>
#include <vector>

struct RgsaddleBand;

namespace eonc {

class NudgedElasticBand;

/// One rgsaddle band step. Matter owns positions; the session owns the
/// projected-force assembly and the inner stepper.
class XtsciBand final : public BandSession {
public:
  XtsciBand(NudgedElasticBand &neb, const Parameters &params);
  ~XtsciBand() override;

  void syncFromPath() override;
  void reset() override;
  void step(double maxMove) override;

private:
  friend int xtsciBandSurface(void *user, void *request);
  friend int xtsciSolidBandSurface(void *user, void *request);
  // Solid-state step (rgsaddle ABI minor 17): positions and cells move.
  void stepSolid();
  // True when the session's band is the host path, bit for bit.
  bool sessionMatchesPath() const;
  // work(0) .. work(n - 1), on the image pool with [Main] parallel.
  template <typename Work> void forImages(int64_t n, Work &&work);

  NudgedElasticBand *m_neb;
  RgsaddleBand *m_band{nullptr};
  std::vector<double> m_springKs;
  std::vector<double> m_cell;
  std::vector<AtomMatrix> m_fixed;
  double m_maxMove{0.2};
  // The band carries one cell per image (NEB solid_state).
  bool m_solid{false};
  // [Main] parallel: the surface evaluates its images on the image pool.
  bool m_threads{false};
  // Reason from the last solid-state trial cell the minimum-image check
  // refused. Empty when that callback did not refuse a cell.
  std::string m_surfaceError;
};

} // namespace eonc
