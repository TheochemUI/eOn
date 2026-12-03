// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <mutex>

namespace eonc {
/// Protects evaluations of rgpot kernels backed by process-global state.
std::mutex &rgpotProcessMutex();
} // namespace eonc
