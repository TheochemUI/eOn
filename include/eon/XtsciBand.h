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

#include <array>
#include <cstdint>
#include <vector>

struct RgsaddleBand;

namespace eonc {

class NudgedElasticBand;

/// One rgsaddle band step. Matter owns positions; the session owns the
/// projected-force assembly and the inner stepper.
class XtsciBand final : public BandSession {
public:
  /// Throws std::invalid_argument for a band that carries() turns down.
  XtsciBand(NudgedElasticBand &neb, const Parameters &params);
  ~XtsciBand() override;

  /// True when the session assembles the force that eOn projects for
  /// `options`: a uniform spring, the improved tangent, the doubly nudged
  /// force with its switching function, and every fixed atom held on all
  /// three axes at one place in every image. A solid-state band with a
  /// climbing image needs rgsaddle 0.6.0. An eOn optimizer steps any other
  /// band.
  [[nodiscard]] static bool carries(const NudgedElasticBand &neb,
                                    const neb_options_t &options);

  /// True when rgsaddle owns the band stepper for `method` under `params`
  /// (L-BFGS, FIRE, xtsci, and QuickMin from ABI minor 16 unless
  /// steepest_descent is requested).
  [[nodiscard]] static bool supportsMethod(OptType method,
                                           const Parameters &params);

  void syncFromPath() override;
  void reset() override;
  void step(double maxMove) override;

private:
  friend int xtsciBandSurface(void *user, void *request);
  friend int xtsciSolidBandSurface(void *user, void *request);
  friend int xtsciBandHvp(void *user, int64_t image, int64_t n_dof,
                          const double *position, const double *vector,
                          double *action);
  // Solid-state step (rgsaddle ABI minor 17): positions and cells move.
  void stepSolid();
  // True when the session's band is the host path, bit for bit.
  bool sessionMatchesPath() const;
  // work(0) .. work(n - 1), on the image pool with [Main] parallel.
  template <typename Work> void forImages(int64_t n, Work &&work);

  NudgedElasticBand *m_neb;
  RgsaddleBand *m_band{nullptr};
  std::vector<double> m_cell;
  std::vector<std::array<int, 3>> m_cellSign;
  std::vector<AtomMatrix> m_fixed;
  VectorXi m_hvpFreeAtoms;
  std::vector<double> m_hvpSqrtMasses;
  double m_maxMove{0.2};
  // The band carries one cell per image (NEB solid_state).
  bool m_solid{false};
  // [Main] parallel: the surface evaluates its images on the image pool.
  bool m_threads{false};
};

} // namespace eonc
