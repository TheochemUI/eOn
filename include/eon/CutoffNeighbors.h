// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include <array>
#include <cstddef>
#include <vector>

namespace eonc {
struct CutoffPair {
  int first;
  int second;
  std::array<int, 3> shift;
  double distanceSquared;
};
// Fully periodic atom-image rows; d = R_j - R_i + shift * cell. A diagonal
// cell with a negative edge spans the same lattice as the cell with that edge
// positive, and shift then counts the positive edge.
std::vector<CutoffPair> periodicCutoffNeighbors(const double *positions,
                                                size_t atoms,
                                                const double *rowMajorCell,
                                                double cutoff,
                                                bool full = true);
} // namespace eonc
