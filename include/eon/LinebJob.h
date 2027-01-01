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
#include "Job.h"
#include "Parameters.h"

#include <cstdint>
#include <string>

namespace eonc {

/// Fixed-energy line-integral nudged elastic band (LI-NEB) through
/// rginstanton (Ásgeirsson, Arnaldsson and Jónsson, J. Chem. Phys. 148,
/// 102334 (2018)). Enable the solver with `-Dwith_rginstanton=true`.
class LinebJob : public Job {
public:
  LinebJob(std::unique_ptr<Parameters> parameters, Runtime &rt)
      : Job(std::move(parameters), rt) {}
  LinebJob(std::shared_ptr<Potential> potPassed, const Parameters &parameters)
      : Job(std::move(potPassed), parameters) {}
  ~LinebJob(void) = default;
  std::vector<std::string> run(void) override;
};

/// True when the linked rginstanton library matches the configured ABI major.
bool linebAvailable();

/// The warning for a rate whose orbit has `negativeModes` negative modes.
/// Empty for one, the number of an instanton.
std::string linebModeWarning(int64_t negativeModes);

} // namespace eonc
