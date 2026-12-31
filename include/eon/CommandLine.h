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

namespace eonc {

/// Runs what the arguments ask for. True when the only argument is --no-cite:
/// the caller then runs the job in config.ini without the citation block.
bool commandLine(int argc, char **argv);

} // namespace eonc
