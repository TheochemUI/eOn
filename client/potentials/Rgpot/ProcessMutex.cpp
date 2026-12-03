// SPDX-License-Identifier: BSD-3-Clause
#include "eon/potentials/RgpotAdapter/ProcessMutex.h"

std::mutex &eonc::rgpotProcessMutex() {
  static std::mutex mutex;
  return mutex;
}
