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

#include <cstdint>
#include <functional>
#include <vector>

namespace eonc {

class Matter;
class NudgedElasticBand;

namespace neb {

/// One byte per atom for a library session: 1 for an atom fixed on all three
/// axes, 0 otherwise. Empty when no atom is.
[[nodiscard]] std::vector<uint8_t> fixedAtomMask(const Matter &image);

/// Energies and energy gradients of `rows` consecutive band images for a
/// library session, row r from image first + r.
///
/// `place(r)` puts the requested coordinates on that image. An image that
/// already holds them keeps its evaluation, so it costs no force call. With
/// `threads`, and potentials that allow it, each row is placed, evaluated and
/// read back on one thread of the image pool; `place` then runs concurrently
/// for different rows. Otherwise every image is placed first and one batch
/// takes them together, each under its band identity (imageOwner).
void evaluateBandRows(NudgedElasticBand &neb, int64_t first, int64_t rows,
                      const std::function<void(int64_t)> &place,
                      double *energies, double *gradients, bool threads);

} // namespace neb
} // namespace eonc
