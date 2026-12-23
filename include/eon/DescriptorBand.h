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

#include <cstddef>
#include <cstdint>
#include <exception>
#include <string_view>
#include <vector>

struct rgsaddle_descriptor_band_t;

namespace eonc {

class NudgedElasticBand;

/// The rgsaddle band whose tangents and springs live in descriptor space
/// ([SOAP NEB] soap_neb_mode = descriptor_riemannian).
///
/// The session differences the SOAP vectors of neighbouring images, pulls the
/// tangent back to Cartesian coordinates and steps the images there; see
/// docs/source/user_guide/neb.md. Matter owns the evaluations, so every
/// energy and force the session asks for comes from the band's own images.
class DescriptorBand final : public BandSession {
public:
  /// Throws when the loaded rgsaddle predates the descriptor band.
  DescriptorBand(NudgedElasticBand &neb, const Parameters &params);
  ~DescriptorBand() override;

  /// Forget the session; the next step opens one on the current path.
  void syncFromPath() override;
  void reset() override;
  /// One stepper step. `maxMove` is not read: [SOAP NEB] max_move caps the
  /// displacement of each atom.
  void step(double maxMove) override;

  /// Largest value of the convergence metric for an image whose largest
  /// force component is one. The session reports that component only, so
  /// this bound times the report never understates the metric.
  [[nodiscard]] static double metricBound(std::string_view metric,
                                          long freeAtoms);

private:
  /// Coordinates of one image as the session holds them, and as Matter
  /// returned them: Matter wraps a periodic image into its cell, the session
  /// does not.
  struct Row {
    AtomMatrix sent;
    AtomMatrix held;
  };
  /// Largest component of the projected force after a step, and the climbing
  /// image, or -1 while none climbs.
  struct Report {
    double force;
    long climber;
  };

  static int32_t surface(void *user, int64_t nImages, int64_t nAtoms,
                         const double *positions, double *energies,
                         double *gradients);
  void evaluate(int64_t nImages, int64_t nAtoms, const double *positions,
                double *energies, double *gradients);
  void open();
  void close();
  /// One step of the open session, written back to the band's images.
  Report advance();
  /// True when the host moved an image since the session last saw it.
  [[nodiscard]] bool pathMoved() const;
  /// Session coordinates onto band image i. Called from pool threads, each
  /// with its own image.
  void place(std::size_t i, const AtomMatrix &row);

  NudgedElasticBand *m_neb;
  rgsaddle_descriptor_band_t *m_band{nullptr};
  neb_options_t m_options;
  uint32_t m_memory{0};
  double m_bound{1.0};
  /// Largest component at which the open session arms its climbing image.
  double m_trigger{0.0};
  std::vector<uint32_t> m_numbers;
  std::vector<uint8_t> m_fixed;
  std::vector<double> m_cell;
  std::vector<Row> m_rows;
  std::exception_ptr m_failure;
  bool m_threads{false};
};

} // namespace eonc
