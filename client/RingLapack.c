/* SPDX-License-Identifier: BSD-3-Clause */
#include <lapacke.h>

#ifdef _WIN32
__declspec(dllexport)
#else
__attribute__((visibility("default")))
#endif
int eon_ring_eigh(int n, double *matrix, double *eigenvalues) {
  return (int)LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', (lapack_int)n,
                             matrix, (lapack_int)n, eigenvalues);
}
