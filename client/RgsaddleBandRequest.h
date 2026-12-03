// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <rgsaddle.h>

// The climbing-image callback uses request bit 1 and the existing image,
// n_images and geometry fields. Older solvers send only the whole-band or
// single-image request shapes.
#ifndef RGSADDLE_REQ_CLIMBING_IMAGE
#define RGSADDLE_REQ_CLIMBING_IMAGE (1ull << 1)
#endif
