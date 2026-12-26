// SPDX-License-Identifier: BSD-3-Clause
#include "eon/CellEdges.h"
#include "eon/CutoffNeighbors.h"
#include <linkcell.hpp>

namespace eonc {
std::vector<CutoffPair> periodicCutoffNeighbors(const double *positions,
                                                size_t atoms,
                                                const double *cell,
                                                double cutoff, bool full) {
  const TurnedCell turned = turnNegativeEdges(Matrix3d::Map(cell));
  const double *h = turned.cell.data();
  const auto box = linkcell::Cell::from_vectors(
      {h[0], h[1], h[2]}, {h[3], h[4], h[5]}, {h[6], h[7], h[8]});
  const auto rows = linkcell::pairs_within(positions, atoms, box, cutoff,
                                           nullptr, 0.0, !full);
  std::vector<CutoffPair> result;
  result.reserve(rows.size());
  for (const auto &pair : rows) {
    auto shift = pair.shift;
    for (std::size_t k = 0; k < 3; ++k) {
      shift[k] *= turned.sign[k];
    }
    result.push_back({pair.i, pair.j, shift, pair.dist2});
  }
  return result;
}
} // namespace eonc
