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
#include "eon/DescriptorBand.h"

#include "eon/CellEdges.h"
#include "eon/NudgedElasticBand.h"

#include "BandSurface.h"
#include "RgsaddleStatus.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <stdexcept>
#include <string>
#include <utility>

namespace eonc {

namespace {

// The descriptor band entered the C interface at this minor.
constexpr uint32_t descriptorBandMinor = 76;

// L-BFGS pairs for the session, or 0 for its FIRE 2.0 stepper.
uint32_t stepperMemory(const Parameters &params) {
  const auto method = params.neb_options().opt_method;
  const auto &optimizer = params.optimizer_options();
  const bool fire =
      method == OptType::FIRE ||
      (method == OptType::XTSCI && optimizer.xtsci.method != "lbfgs");
  return fire
             ? 0U
             : static_cast<uint32_t>(std::max<long>(1, optimizer.lbfgs.memory));
}

} // namespace

double DescriptorBand::metricBound(std::string_view metric, long freeAtoms) {
  if (metric == "norm") {
    return std::sqrt(3.0 * static_cast<double>(freeAtoms));
  }
  if (metric == "max_atom") {
    return std::sqrt(3.0);
  }
  if (metric == "max_component") {
    return 1.0;
  }
  throw std::invalid_argument(std::format(
      "[Nudged Elastic Band] unknown convergence_metric: {}", metric));
}

DescriptorBand::DescriptorBand(NudgedElasticBand &neb, const Parameters &params)
    : m_neb{&neb},
      m_options{params.neb_options()},
      m_memory{stepperMemory(params)},
      m_bound{metricBound(params.optimizer_options().convergence_metric,
                          neb.path.front()->numberOfFreeAtoms())},
      m_fixed{neb::fixedAtomMask(*neb.path.front())},
      m_threads{params.main_options().parallel} {
  rgsaddle_version_t stamp{};
  checkRgsaddle(rgsaddle_abi_stamp(&stamp), "rgsaddle_abi_stamp");
  if (stamp.major != RGSADDLE_ABI_MAJOR || stamp.minor < descriptorBandMinor) {
    throw std::runtime_error(std::format(
        "[SOAP NEB] needs rgsaddle ABI {}.{} or a newer minor at run time "
        "(loaded {}.{})",
        RGSADDLE_ABI_MAJOR, descriptorBandMinor, stamp.major, stamp.minor));
  }
  const Matter &reactant = *neb.path.front();
  const VectorXi numbers = reactant.getAtomicNrs();
  m_numbers.assign(numbers.data(), numbers.data() + numbers.size());
  if (reactant.getPeriodic()) {
    const Matrix3d cell = turnNegativeEdges(reactant.getCell()).cell;
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        m_cell.push_back(cell(r, c));
      }
    }
  }
}

DescriptorBand::~DescriptorBand() { close(); }

void DescriptorBand::close() {
  rgsaddle_descriptor_band_free(m_band);
  m_band = nullptr;
}

void DescriptorBand::syncFromPath() { close(); }

void DescriptorBand::reset() { close(); }

void DescriptorBand::open() {
  close();
  const auto &soap = m_options.soap;
  const auto &spring = m_options.spring;
  const auto &climbing = m_options.climbing_image;

  rgsaddle_descriptor_band_config_t config{};
  config.version = RGSADDLE_VERSION_INIT;
  config.damping = soap.damping;
  config.spring_k = spring.constant;
  config.k_min = spring.weighting.k_min;
  config.k_max = spring.weighting.k_max;
  config.energy_weighted_springs = spring.weighting.enabled ? 1 : 0;
  config.climbing_image = climbing.enabled ? 1 : 0;
  // The session compares its largest component; eOn's triggers are values of
  // the convergence metric. Dividing by the bound arms the climbing image
  // once the metric is certain to be under the trigger.
  m_trigger = std::max(climbing.trigger_force,
                       climbing.trigger_factor *
                           std::max(0.0, m_neb->baselineForce())) /
              m_bound;
  config.ci_trigger_force = m_trigger;
  config.trust_radius = soap.max_move;
  config.max_move = soap.max_move;
  // eOn decides convergence from metricBound() times the reported component.
  // A step from a band under force_tol returns it unmoved, so the session
  // takes half that value and never stops short of eOn's own test.
  config.force_tol = 0.5 * m_options.force_tolerance / m_bound;
  // Length of the first step over the force, in Angstrom^2/eV: the stepper's
  // opening inverse curvature, 0.05 in rgsaddle.
  config.step_size = 0.05;
  config.manifold_tangent_projection = soap.project_tangent ? 1 : 0;
  // As eonc::neb::constrainForce: rigid motion is removed only when no atom
  // anchors the frame.
  config.remove_translation = m_fixed.empty() ? 1 : 0;

  rgsaddle_descriptor_spec_t spec{};
  spec.kind = RGSADDLE_DESC_SOAP;
  spec.max_radial = static_cast<uint32_t>(soap.max_radial);
  spec.max_angular = static_cast<uint32_t>(soap.max_angular);
  spec.lbfgs_history = m_memory;
  spec.cutoff = soap.cutoff;
  spec.gaussian_width = soap.density_width;
  spec.scale_normalized_damping = 1;

  const std::size_t images = m_neb->path.size();
  const auto dof = static_cast<std::ptrdiff_t>(3) * m_neb->atoms;
  std::vector<double> positions(images * static_cast<std::size_t>(dof));
  m_rows.resize(images);
  for (std::size_t i = 0; i < images; ++i) {
    const AtomMatrix &pos = m_neb->path[i]->getPositions();
    m_rows[i] = {pos, pos};
    std::copy(pos.data(), pos.data() + dof,
              positions.begin() + static_cast<std::ptrdiff_t>(i) * dof);
  }
  checkRgsaddle(rgsaddle_descriptor_band_create(
                    &config, &spec, static_cast<int64_t>(images), m_neb->atoms,
                    positions.data(), m_numbers.data(),
                    m_cell.empty() ? nullptr : m_cell.data(),
                    m_fixed.empty() ? nullptr : m_fixed.data(), &m_band),
                "rgsaddle_descriptor_band_create");
}

bool DescriptorBand::pathMoved() const {
  for (std::size_t i = 0; i < m_rows.size(); ++i) {
    if (m_neb->path[i]->getPositions() != m_rows[i].held) {
      return true;
    }
  }
  return false;
}

void DescriptorBand::place(std::size_t i, const AtomMatrix &row) {
  Row &known = m_rows[i];
  if (row == known.sent) {
    return;
  }
  Matter &image = *m_neb->path[i];
  image.setPositions(row);
  known.sent = row;
  known.held = image.getPositions();
}

int32_t DescriptorBand::surface(void *user, int64_t nImages, int64_t nAtoms,
                                const double *positions, double *energies,
                                double *gradients) {
  auto *self = static_cast<DescriptorBand *>(user);
  try {
    self->evaluate(nImages, nAtoms, positions, energies, gradients);
    return RGSADDLE_OK;
  } catch (...) {
    // No exception may cross the library. step() raises it again, so a
    // cancelled job or a potential's error keeps its type and its text.
    self->m_failure = std::current_exception();
    return RGSADDLE_SURFACE_FAILED;
  }
}

void DescriptorBand::evaluate(int64_t nImages, int64_t nAtoms,
                              const double *positions, double *energies,
                              double *gradients) {
  const auto band = static_cast<int64_t>(m_rows.size());
  const auto dof = static_cast<std::ptrdiff_t>(3 * nAtoms);
  if (nAtoms != m_neb->atoms) {
    throw std::runtime_error("[SOAP NEB] surface request for another system");
  }
  auto row = [&](int64_t r) -> AtomMatrix {
    return AtomMatrix::Map(positions + r * dof, nAtoms, 3);
  };
  // The session asks for the two fixed ends once, then for the interior
  // images. With two interior images both requests carry two rows, and only
  // the coordinates tell them apart.
  if (nImages == 2 && row(0) == m_rows.front().sent &&
      row(1) == m_rows.back().sent) {
    const std::size_t ends[] = {0, m_rows.size() - 1};
    for (std::size_t r = 0; r < 2; ++r) {
      Matter &image = *m_neb->path[ends[r]];
      energies[r] = image.getPotentialEnergy();
      AtomMatrix::Map(gradients + static_cast<std::ptrdiff_t>(r) * dof, nAtoms,
                      3) = -image.getForces();
    }
    return;
  }
  if (nImages != band && nImages != band - 2) {
    throw std::runtime_error(std::format(
        "[SOAP NEB] surface request for {} of {} band images", nImages, band));
  }
  const int64_t first = nImages == band ? 0 : 1;
  neb::evaluateBandRows(
      *m_neb, first, nImages,
      [&](int64_t r) { place(static_cast<std::size_t>(first + r), row(r)); },
      energies, gradients, m_threads);
}

void DescriptorBand::step(double /*maxMove*/) {
  if (m_band == nullptr || pathMoved()) {
    open();
  }
  Report taken = advance();
  // The session arms its climbing image after the projection it reports, so
  // this force can be the residual of a band that did not climb yet. One more
  // step projects the band with the image climbing, before eOn reads the
  // force as converged. The session arms once, so this repeats once.
  if (m_options.climbing_image.enabled && taken.climber < 0 &&
      taken.force <= m_trigger &&
      m_bound * taken.force < m_options.force_tolerance) {
    taken = advance();
  }
  m_neb->adoptSessionForce(m_bound * taken.force, taken.climber);
}

DescriptorBand::Report DescriptorBand::advance() {
  const std::size_t images = m_rows.size();
  // The session returns to its start point when it rejects the trial, and
  // does not hand its evaluation back.
  struct Start {
    AtomMatrix row;
    AtomMatrix forces;
    double energy;
  };
  std::vector<Start> start;
  start.reserve(images - 2);
  for (std::size_t i = 1; i + 1 < images; ++i) {
    Matter &image = *m_neb->path[i];
    const AtomMatrix forces = image.getForcesRaw();
    start.push_back({m_rows[i].sent, forces, image.getPotentialEnergy()});
  }

  m_failure = nullptr;
  rgsaddle_descriptor_band_report_t report{};
  const int rc = rgsaddle_descriptor_band_step(m_band, &DescriptorBand::surface,
                                               this, &report);
  if (m_failure) {
    std::rethrow_exception(std::exchange(m_failure, nullptr));
  }
  checkRgsaddle(rc, "rgsaddle_descriptor_band_step");

  const auto dof = static_cast<std::ptrdiff_t>(3) * m_neb->atoms;
  std::vector<double> positions(images * static_cast<std::size_t>(dof));
  checkRgsaddle(rgsaddle_descriptor_band_positions(m_band, positions.data(),
                                                   positions.size()),
                "rgsaddle_descriptor_band_positions");
  for (std::size_t i = 1; i + 1 < images; ++i) {
    const AtomMatrix row =
        AtomMatrix::Map(positions.data() + static_cast<std::ptrdiff_t>(i) * dof,
                        m_neb->atoms, 3);
    const Start &before = start[i - 1];
    const bool restored = row != m_rows[i].sent && row == before.row;
    place(i, row);
    if (restored) {
      m_neb->path[i]->setEvaluation(before.forces, before.energy);
    }
  }
  return {report.max_force, static_cast<long>(report.climbing_index)};
}

} // namespace eonc
