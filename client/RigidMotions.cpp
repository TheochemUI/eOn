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
#include "eon/RigidMotions.h"
#include "eon/EonLogger.h"
#include "eon/GeometryAnalysis.h"
#include "eon/Matter.h"
#include "eon/ObjectiveFunction.h"

#include <algorithm>
#include <numeric>
#include <vector>

namespace {

// Relative to the largest eigenvalue, so a frozen atom may move by 1e-6 of
// the size of the structure. Coordinates in a file are not sharper.
constexpr double kHeld = 1.0e-12;

// Combinations of the given motions that leave every frozen coordinate where
// it is.
std::vector<Eigen::VectorXd>
combinationsThatHold(const std::vector<Eigen::VectorXd> &motions,
                     const std::vector<Eigen::Index> &frozen) {
  const auto count = static_cast<Eigen::Index>(motions.size());
  Eigen::MatrixXd moved(static_cast<Eigen::Index>(frozen.size()), count);
  // Shifts have no unit and turns have a length. At this scale the fastest
  // atom of each motion moves by one.
  Eigen::VectorXd scale(count);
  for (Eigen::Index k = 0; k < count; ++k) {
    const auto &motion = motions[static_cast<size_t>(k)];
    const double largest = motion.cwiseAbs().maxCoeff();
    scale(k) = largest > 0.0 ? 1.0 / largest : 0.0;
    for (size_t row = 0; row < frozen.size(); ++row) {
      moved(static_cast<Eigen::Index>(row), k) = motion(frozen[row]) * scale(k);
    }
  }
  const Eigen::MatrixXd normal = moved.transpose() * moved;
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> modes(normal);
  std::vector<Eigen::VectorXd> out;
  if (modes.info() != Eigen::Success) {
    return out;
  }
  const double limit = kHeld * std::max(1.0, modes.eigenvalues().maxCoeff());
  for (Eigen::Index k = 0; k < count; ++k) {
    if (modes.eigenvalues()(k) > limit) {
      continue;
    }
    Eigen::VectorXd motion = Eigen::VectorXd::Zero(motions.front().size());
    for (Eigen::Index j = 0; j < count; ++j) {
      motion += modes.eigenvectors()(j, k) * scale(j) *
                motions[static_cast<size_t>(j)];
    }
    for (const Eigen::Index at : frozen) {
      motion(at) = 0.0;
    }
    out.push_back(std::move(motion));
  }
  return out;
}

Eigen::MatrixXd columns(const std::vector<Eigen::VectorXd> &vectors,
                        size_t first, size_t last,
                        const std::vector<Eigen::Index> &rows) {
  Eigen::MatrixXd out(static_cast<Eigen::Index>(rows.size()),
                      static_cast<Eigen::Index>(last - first));
  for (size_t k = first; k < last; ++k) {
    for (size_t row = 0; row < rows.size(); ++row) {
      out(static_cast<Eigen::Index>(row),
          static_cast<Eigen::Index>(k - first)) = vectors[k](rows[row]);
    }
  }
  return out;
}

} // namespace

namespace eonc {

RigidMotions rigidMotions(const Matter &matter, bool freeAtomsOnly) {
  RigidMotions out;
  const long atoms = matter.numberOfAtoms();
  std::vector<Eigen::Index> rows;
  std::vector<Eigen::Index> frozen;
  for (long i = 0; i < atoms; ++i) {
    const auto mask = matter.getFixedMask(i);
    const bool whole = mask[0] && mask[1] && mask[2];
    for (int axis = 0; axis < 3; ++axis) {
      if (mask[static_cast<size_t>(axis)]) {
        frozen.push_back(3 * i + axis);
      }
      if (!freeAtomsOnly || !whole) {
        rows.push_back(3 * i + axis);
      }
    }
  }
  out.held = !frozen.empty();
  out.shifts.resize(static_cast<Eigen::Index>(rows.size()), 0);
  out.turns.resize(static_cast<Eigen::Index>(rows.size()), 0);
  if (atoms < 2) {
    return out;
  }

  std::vector<Eigen::VectorXd> motions =
      geometry::shiftsAndTurns(matter.getPositions());
  size_t shifts = 3;
  if (out.held) {
    const std::vector<Eigen::VectorXd> all =
        combinationsThatHold(motions, frozen);
    motions.resize(3);
    motions = combinationsThatHold(motions, frozen);
    shifts = motions.size();
    motions.insert(motions.end(), all.begin(), all.end());
  }
  // The shifts come first, so the later vectors are turns about the centre
  // once their share of the shifts is gone.
  const std::vector<Eigen::VectorXd> basis =
      out.held ? geometry::orthonormalized(motions, 1.0e-6)
               : geometry::orthonormalized(motions);
  shifts = std::min(shifts, basis.size());
  out.shifts = columns(basis, 0, shifts, rows);
  out.turns = columns(basis, shifts, basis.size(), rows);
  return out;
}

RigidMotions rigidMotions(const std::vector<const Matter *> &images) {
  RigidMotions out;
  Eigen::Index atoms = 0;
  for (const Matter *image : images) {
    const long own = image->numberOfAtoms();
    for (long i = 0; i < own; ++i) {
      const auto mask = image->getFixedMask(i);
      out.held = out.held || mask[0] || mask[1] || mask[2];
    }
    atoms += own;
    if (own < 2 || out.held) {
      return out;
    }
  }
  if (atoms == 0) {
    return out;
  }
  AtomMatrix all(atoms, 3);
  Eigen::Index row = 0;
  for (const Matter *image : images) {
    const AtomMatrix positions = image->getPositions();
    all.middleRows(row, positions.rows()) = positions;
    row += positions.rows();
  }
  std::vector<Eigen::Index> rows(static_cast<size_t>(3 * atoms));
  std::iota(rows.begin(), rows.end(), Eigen::Index{0});
  const std::vector<Eigen::VectorXd> basis =
      geometry::orthonormalized(geometry::shiftsAndTurns(all));
  const size_t shifts = std::min<size_t>(3, basis.size());
  out.shifts = columns(basis, 0, shifts, rows);
  out.turns = columns(basis, shifts, basis.size(), rows);
  return out;
}

void RigidRemoval::prepare(ObjectiveFunction &objf) {
  if (!m_enabled) {
    return;
  }
  m_motions = objf.rigidMotions();
  MatrixXd &shifts = m_motions.shifts;
  MatrixXd &turns = m_motions.turns;
  if (m_keepShifts) {
    shifts.resize(shifts.rows(), 0);
  }
  if (m_keepTurns) {
    turns.resize(turns.rows(), 0);
  }
  if (shifts.cols() == 0 && turns.cols() == 0) {
    EONC_LOG_INFO("[Optimizer] lbfgs_project_rigid removes nothing: each shift "
                  "or turn moves a frozen atom or changes the energy.");
    m_enabled = false;
    return;
  }

  VectorXd left = objf.potentialForce();
  const VectorXd shifting = shifts.transpose() * left;
  const VectorXd turning = turns.transpose() * left;
  left -= shifts * shifting + turns * turning;
  const double rest = left.norm();
  if (shifting.norm() > rest) {
    EONC_LOG_INFO("[Optimizer] Most of the force shifts all atoms together, so "
                  "lbfgs_project_rigid leaves the shifts in from here on.");
    m_keepShifts = true;
    shifts.resize(shifts.rows(), 0);
  }
  if (turning.norm() > rest) {
    EONC_LOG_INFO("[Optimizer] Most of the force turns all atoms together, as "
                  "in a crystal, so lbfgs_project_rigid leaves the turns in "
                  "from here on.");
    m_keepTurns = true;
    turns.resize(turns.rows(), 0);
  }
}

void RigidRemoval::apply(VectorXd &vec) const {
  if (!m_enabled) {
    return;
  }
  for (const MatrixXd *motions : {&m_motions.shifts, &m_motions.turns}) {
    for (Eigen::Index k = 0; k < motions->cols(); ++k) {
      const VectorXd motion = motions->col(k);
      vec -= vec.dot(motion) * motion;
    }
  }
}

RigidRemoval::Kind RigidRemoval::kind() const {
  const bool shifts = m_motions.shifts.cols() > 0;
  const bool turns = m_motions.turns.cols() > 0;
  if (!m_enabled || (!shifts && !turns)) {
    return Kind::None;
  }
  if (m_motions.held || !shifts) {
    return Kind::Other;
  }
  return turns ? Kind::ShiftsAndTurns : Kind::Shifts;
}

} // namespace eonc
