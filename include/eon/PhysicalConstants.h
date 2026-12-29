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

namespace eonc::constants {

/// Boltzmann constant in eV / K, correctly rounded from exact SI 2019
/// values (k_B = 1.380649e-23 J / K, e = 1.602176634e-19 C).
inline constexpr double kBoltzmannEvPerK = 8.617333262145177e-5;

/// Planck constant h in eV * s, correctly rounded from exact SI 2019
/// values (h = 6.62607015e-34 J s, e = 1.602176634e-19 C).
inline constexpr double kPlanckEvS = 4.135667696923859e-15;

/// Reduced Planck constant hbar = h / (2 pi) in eV * s.
inline constexpr double kHbarEvS = 6.582119569509066e-16;

/// hbar in eV^0.5 amu^0.5 Angstrom, correctly rounded from exact SI 2019
/// values and the CODATA 2022 dalton (1.66053906892e-27 kg).
inline constexpr double kHbarNatural = 0.06465415129579072;

/// Natural time unit sqrt(amu Angstrom^2 / eV) in femtoseconds
/// (CODATA 2022 dalton).
inline constexpr double kTimeUnitFs = 10.180505717871193;

} // namespace eonc::constants
