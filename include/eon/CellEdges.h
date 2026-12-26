// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include "eon/Eigen.h"
#include <array>

namespace eonc {

/// A cell and, per lattice vector, the sign that takes it back to the cell it
/// came from.
struct TurnedCell {
  Matrix3d cell;
  std::array<int, 3> sign{1, 1, 1};
};

/// Turn each lattice vector (a row) whose diagonal entry is negative.
///
/// A vector and its negative span the same lattice, so energies, forces,
/// stresses and closest images do not change. Several potentials and neighbour
/// lists take a box edge as a positive length and lose the pairs that cross
/// the face of a negative one. A cell that would come out left-handed or flat
/// is returned as it is.
[[nodiscard]] inline TurnedCell turnNegativeEdges(const Matrix3d &cell) {
  TurnedCell turned{cell};
  bool any = false;
  for (int k = 0; k < 3; ++k) {
    if (cell(k, k) < 0.0) {
      // 0 - x keeps a zero entry at +0.
      turned.cell.row(k) = Eigen::RowVector3d::Zero() - cell.row(k);
      turned.sign[static_cast<std::size_t>(k)] = -1;
      any = true;
    }
  }
  if (any && !(turned.cell.determinant() > 0.0)) {
    return TurnedCell{cell};
  }
  return turned;
}

} // namespace eonc
