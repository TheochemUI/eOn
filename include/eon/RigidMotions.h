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

#include <vector>

namespace eonc {

class Matter;
class ObjectiveFunction;

/// Shifts and turns of all atoms together that move no frozen coordinate.
/// Each column is a unit vector over the coordinates of the optimizer, and
/// all columns are orthogonal to each other.
struct RigidMotions {
  MatrixXd shifts;
  MatrixXd turns;
  /// True when a coordinate is frozen.
  bool held{false};
};

/// The rigid motions of one structure. freeAtomsOnly leaves out the rows of
/// the atoms that are frozen on all axes, as Matter::getPositionsFreeV does.
RigidMotions rigidMotions(const Matter &matter, bool freeAtomsOnly);

/// The motions of all images of a band as one body. None when an image has a
/// frozen atom.
RigidMotions rigidMotions(const std::vector<const Matter *> &images);

/// lbfgs_project_rigid for one optimizer: which rigid motions leave the force
/// and the step at the current geometry.
///
/// A periodic cell does not say whether it holds a molecule or a crystal, and
/// an outer field or the springs of a band pull on all atoms too. So the
/// forces decide: shifts or turns stay in for the rest of the run once the
/// force along them is larger than all the force that is left without them.
/// A free structure has no force along them, and a run cannot get stuck above
/// its minimum.
class RigidRemoval {
public:
  enum class Kind { None, Shifts, ShiftsAndTurns, Other };

  explicit RigidRemoval(bool enabled) : m_enabled{enabled} {}

  /// Call once per step, before apply().
  void prepare(ObjectiveFunction &objf);
  void apply(VectorXd &vec) const;
  [[nodiscard]] Kind kind() const;

private:
  bool m_enabled;
  bool m_keepShifts{false};
  bool m_keepTurns{false};
  RigidMotions m_motions;
};

} // namespace eonc
