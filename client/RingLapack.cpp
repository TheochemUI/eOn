/* SPDX-License-Identifier: BSD-3-Clause */
#if defined(_MSC_VER)
#include <complex>
// LAPACKE accepts these C++ types for declarations of complex routines.
#define lapack_complex_float std::complex<float>
#define lapack_complex_double std::complex<double>
#endif
#include <lapacke.h>

extern "C"
#ifdef _WIN32
    __declspec(dllexport)
#else
    __attribute__((visibility("default")))
#endif
    int
    eon_ring_eigh(int n, double *matrix, double *eigenvalues) {
  return (int)LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', (lapack_int)n, matrix,
                             (lapack_int)n, eigenvalues);
}
