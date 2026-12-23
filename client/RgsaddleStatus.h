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

#include <rgsaddle.h>

#include <stdexcept>
#include <string>

namespace eonc {

/// Throws std::runtime_error naming the call and its rgsaddle status, unless
/// `rc` is RGSADDLE_OK.
inline void checkRgsaddle(int rc, const char *what) {
  if (rc != RGSADDLE_OK) {
    throw std::runtime_error(
        std::string(what) + ": " +
        rgsaddle_status_name(static_cast<rgsaddle_status_t>(rc)));
  }
}

} // namespace eonc
