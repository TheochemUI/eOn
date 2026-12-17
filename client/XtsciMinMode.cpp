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
#include "eon/XtsciMinMode.h"

#include "eon/FiniteDifference.h"
#include "eon/HelperFunctions.h"
#include "eon/SafeMath.h"

#include <rgsaddle.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace eonc {
namespace {

struct MinModeUser {
  // The host centre. It keeps its evaluation: a request at its own
  // coordinates reads the cache, and displaced probes go to `probe`.
  Matter *matter;
  Matter *probe;
  const AtomMatrix *fixed;
};

rgsaddle_status_t surfaceCallback(void *user, rgsaddle_surface_request_t *req) {
  auto *ctx = static_cast<MinModeUser *>(user);
  if (ctx == nullptr || ctx->matter == nullptr || ctx->probe == nullptr ||
      req == nullptr || req->positions == nullptr || req->energies == nullptr ||
      req->gradients == nullptr || req->n_images != 1) {
    return RGSADDLE_SURFACE_FAILED;
  }
  try {
    const auto nAtoms = ctx->matter->numberOfAtoms();
    if (req->n_atoms != nAtoms) {
      return RGSADDLE_SHAPE;
    }
    AtomMatrix pos = AtomMatrix::Map(req->positions, nAtoms, 3);
    if (ctx->fixed != nullptr) {
      for (int j = 0; j < nAtoms; ++j) {
        if (ctx->matter->getFixed(j)) {
          pos.row(j) = ctx->fixed->row(j);
        }
      }
    }
    Matter *at = ctx->matter;
    if (at->getPositions() != pos) {
      at = ctx->probe;
      if (at->getPositions() != pos) {
        at->setPositions(pos);
      }
    }
    req->energies[0] = at->getPotentialEnergy();
    const AtomMatrix &force = at->getForces();
    const auto dof = static_cast<Eigen::Index>(force.size());
    for (Eigen::Index k = 0; k < dof; ++k) {
      req->gradients[k] = -force.data()[k];
    }
    return RGSADDLE_OK;
  } catch (...) {
    return RGSADDLE_SURFACE_FAILED;
  }
}

void checkStatus(int rc, const char *what) {
  if (rc == RGSADDLE_OK) {
    return;
  }
  throw std::runtime_error(
      std::string(what) + ": " +
      rgsaddle_status_name(static_cast<rgsaddle_status_t>(rc)));
}

} // namespace

XtsciMinMode::XtsciMinMode(std::shared_ptr<Matter> matter,
                           const Parameters &params,
                           std::shared_ptr<Potential> pot)
    : LowestEigenmode(pot, params) {
  if (matter) {
    m_eigenvector = AtomMatrix::Zero(matter->numberOfAtoms(), 3);
  }
}

void XtsciMinMode::compute(std::shared_ptr<Matter> matter,
                           AtomMatrix initialDirection) {
  if (!matter) {
    throw std::runtime_error("xtsci min-mode requires a geometry");
  }
  rgsaddle_version_t stamp{};
  checkStatus(rgsaddle_abi_stamp(&stamp), "rgsaddle_abi_stamp");
  if (stamp.major != RGSADDLE_ABI_MAJOR) {
    throw std::runtime_error("incompatible rgsaddle ABI");
  }
  const auto nAtoms = matter->numberOfAtoms();
  if (initialDirection.rows() != nAtoms || initialDirection.cols() != 3) {
    throw std::runtime_error("xtsci min-mode direction shape");
  }
  // rgsaddle does not see eOn's fixed-atom mask. Zero constrained
  // components before the estimate, and again on the mode it returns.
  initialDirection = initialDirection.array() * matter->getFree().array();
  // A direction without a norm names no mode. The host dimer normalizes it
  // to zero and reports a zero curvature along it; rgsaddle refuses such a
  // mode, so the estimate is the same here without a session call.
  if (!(initialDirection.norm() > 1.0e-14)) {
    m_eigenvector = AtomMatrix::Zero(nAtoms, 3);
    m_eigenvalue = 0.0;
    statsCurvature = 0.0;
    statsRotations = 0;
    totalIterations += 1;
    return;
  }
  const AtomMatrix saved = matter->getPositions();
  m_fixed = saved;
  const auto &dim = params.dimer_options();
  rgsaddle_minmode_config_t config{};
  config.version = RGSADDLE_VERSION_INIT;
  config.flags = 0;
  // Dimer rotation. Lanczos is the same session with kind Lanczos.
  const bool lanczos = params.saddle_search_options().minmode_method ==
                       LowestEigenmode::MINMODE_LANCZOS;
  config.kind = lanczos ? RGSADDLE_MINMODE_LANCZOS : RGSADDLE_MINMODE_DIMER;
  config.method = params.optimizer_options().xtsci.method == "lbfgs"
                      ? RGSADDLE_METHOD_LBFGS
                      : RGSADDLE_METHOD_FIRE;
  // dr is the finite-difference length in Angstrom, the separation the
  // host dimer and Lanczos use; rotation_angle is a rotation trial angle
  // in radians and does not belong here.
  const double fd = params.main_options().finiteDifference;
  config.dr = fd > 0.0 ? fd : 1.0e-3;
  // The improved dimer has no torque stop: the angle test or rotations_max
  // ends its rotation. rgsaddle ends a rotation once the rotational force
  // is at or below rotation_tol, and from 0.3.0 it also reads a
  // rotation_tol of 1e-4 or more as the classic torque window.
  config.rotation_tol = lanczos || !dim.improved ? dim.torque_min : 0.0;
  config.max_rotations = std::max<long>(1, dim.rotations_max);
  config.krylov_dim = 12;
  config.force_tol = 0.0;
  // Zero cap: rotation only. The climb uses the host optimizer.
  config.max_move = 0.0;
#if RGSADDLE_ABI_MINOR >= 5
  config.rotation_angle_tol = eonc::helpers::pi * dim.converged_angle / 180.0;
  config.difference =
      parseFdScheme(params.hessian_options().fd_scheme) == FdScheme::OneSided
          ? RGSADDLE_DIFFERENCE_FORWARD
          : RGSADDLE_DIFFERENCE_CENTRAL;
#endif

  Matter probe(*matter);
  MinModeUser ctx{matter.get(), &probe, &m_fixed};
  const size_t callsBefore = matter->getPotentialCalls();
  rgsaddle_report_t report{};
  std::vector<double> mode(static_cast<size_t>(3 * nAtoms), 0.0);
#if RGSADDLE_ABI_MINOR >= 5
  // One session for the whole search: the refreshed mode seeds the next
  // estimate, and the host's gradient at the centre is handed over so the
  // session does not evaluate the centre again.
  if (m_session != nullptr && m_sessionAtoms != nAtoms) {
    rgsaddle_minmode_free(m_session);
    m_session = nullptr;
  }
  if (m_session == nullptr) {
    m_session = rgsaddle_minmode_create(&config, nAtoms, saved.data(),
                                        initialDirection.data());
    if (m_session == nullptr) {
      throw std::runtime_error("rgsaddle_minmode_create failed");
    }
    m_sessionAtoms = nAtoms;
  } else if (initialDirection != m_eigenvector) {
    checkStatus(rgsaddle_minmode_set_mode(m_session, initialDirection.data()),
                "rgsaddle_minmode_set_mode");
  }
  const AtomMatrix gradient = -matter->getForces();
#if RGSADDLE_ABI_MINOR >= 22
  // From minor 22 a dimer session carries its rotation history across
  // translations. eOn's dimer starts each rotation afresh; the reset
  // drops that history and keeps the mode.
  if (!lanczos) {
    checkStatus(rgsaddle_minmode_reset(m_session), "rgsaddle_minmode_reset");
  }
#endif
  checkStatus(
      rgsaddle_minmode_set_position(m_session, saved.data(), gradient.data()),
      "rgsaddle_minmode_set_position");
  const int rc =
      xts_minmode_estimate(m_session, surfaceCallback, &ctx, &report);
  checkStatus(rc, "rgsaddle_minmode_estimate");
#if RGSADDLE_ABI_MINOR >= 22
  // From minor 22 a Lanczos estimate is one Hessian action and the host
  // repeats it. The loop stops as eOn's Lanczos does: the curvature
  // changes by less than [Lanczos] tolerance, or max_iterations actions.
  // With quit_early, a first curvature within tolerance of the previous
  // estimate keeps the incoming mode after one action, as eOn's Lanczos
  // does.
  if (lanczos) {
    const auto &lz = params.lanczos_options();
    const bool early =
        lz.quit_early && m_eigenvalue != 0.0 &&
        eonc::safemath::safe_div(std::fabs(report.curvature - m_eigenvalue),
                                 std::fabs(m_eigenvalue), 1.0) <= lz.tolerance;
    if (early) {
      checkStatus(rgsaddle_minmode_set_mode(m_session, initialDirection.data()),
                  "rgsaddle_minmode_set_mode");
    }
    int32_t rotations = report.rotations;
    for (long k = 1; !early && k < std::max(1L, lz.max_iterations); ++k) {
      const double previous = report.curvature;
      checkStatus(
          xts_minmode_estimate(m_session, surfaceCallback, &ctx, &report),
          "rgsaddle_minmode_estimate");
      rotations += report.rotations;
      if (eonc::safemath::safe_div(std::fabs(report.curvature - previous),
                                   std::fabs(previous), 1.0) < lz.tolerance) {
        break;
      }
    }
    report.rotations = rotations;
  }
#endif
  checkStatus(rgsaddle_minmode_mode(m_session, mode.data()),
              "rgsaddle_minmode_mode");
#else
  RgsaddleMinMode *session = rgsaddle_minmode_create(
      &config, nAtoms, saved.data(), initialDirection.data());
  if (session == nullptr) {
    throw std::runtime_error("rgsaddle_minmode_create failed");
  }
  const int rc = rgsaddle_minmode_step(session, surfaceCallback, &ctx, &report);
  const int modeRc = rgsaddle_minmode_mode(session, mode.data());
  rgsaddle_minmode_free(session);
  checkStatus(rc, "rgsaddle_minmode_step");
  checkStatus(modeRc, "rgsaddle_minmode_mode");
#endif
  m_eigenvector = AtomMatrix::Map(mode.data(), nAtoms, 3);
  m_eigenvector = m_eigenvector.array() * matter->getFree().array();
  const double modeNorm = m_eigenvector.norm();
  if (modeNorm > 1.0e-14) {
    m_eigenvector /= modeNorm;
  } else {
    m_eigenvector.setZero();
  }
#if RGSADDLE_ABI_MINOR >= 5
  if (m_session != nullptr && modeNorm > 1.0e-14) {
    checkStatus(rgsaddle_minmode_set_mode(m_session, m_eigenvector.data()),
                "rgsaddle_minmode_set_mode");
  }
#endif
  m_eigenvalue = report.curvature;
  statsCurvature = report.curvature;
  statsRotations = report.rotations;
  totalIterations += 1;
  totalForceCalls +=
      static_cast<long>(matter->getPotentialCalls() - callsBefore);
}

XtsciMinMode::~XtsciMinMode() {
  if (m_session != nullptr) {
    rgsaddle_minmode_free(m_session);
  }
}

double XtsciMinMode::getEigenvalue() { return m_eigenvalue; }

AtomMatrix XtsciMinMode::getEigenvector() { return m_eigenvector; }

} // namespace eonc
