// SPDX-License-Identifier: GPL-3.0-only
// Standalone field example. LP64 BLAS/LAPACK using the gfortran >= 8 ABI.
// Define PCBPHYS_SCIPY_OPENBLAS for LP64 OpenBLAS symbols prefixed by scipy_.
// No Python interpreter, NumPy arrays or global initialization are needed.
#include "../pcbphys_field.h"
#ifdef PCBPHYS_TEST_FACADE
#include "../../pcbphys.hpp"
#endif
#include <cmath>
#include <cstddef>
#include <cstdio>

#ifdef PCBPHYS_SCIPY_OPENBLAS
#define BLAS(x) scipy_##x##_
#else
#define BLAS(x) x##_
#endif

extern "C" {
void BLAS(dpotrf)(char *, int *, double *, int *, int *, size_t);
void BLAS(dpotrs)(char *, int *, int *, double *, int *, double *, int *, int *, size_t);
void BLAS(dtrtrs)(char *, char *, char *, int *, int *, double *, int *, double *, int *, int *,
                  size_t, size_t, size_t);
void BLAS(dgesdd)(char *, int *, int *, double *, int *, double *, double *, int *, double *, int *,
                  double *, int *, int *, int *, size_t);
void BLAS(dgemm)(char *, char *, int *, int *, int *, double *, double *, int *, double *, int *,
                 double *, double *, int *, size_t, size_t);
}

static pcbphys_field_lapack routines() {
    // Character arguments to these Fortran procedures all have length 1.
    return {
        [](char *u, int *n, double *a, int *lda, int *info) { BLAS(dpotrf)(u, n, a, lda, info, 1); },
        [](char *u, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info) {
            BLAS(dpotrs)(u, n, nrhs, a, lda, b, ldb, info, 1);
        },
        [](char *u, char *t, char *d, int *n, int *nrhs, double *a, int *lda, double *b,
           int *ldb, int *info) { BLAS(dtrtrs)(u, t, d, n, nrhs, a, lda, b, ldb, info, 1, 1, 1); },
        [](char *job, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
           double *vt, int *ldvt, double *work, int *lwork, int *iwork, int *info) {
            BLAS(dgesdd)(job, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info, 1);
        },
        [](char *ta, char *tb, int *m, int *n, int *k, double *alpha, double *a,
           int *lda, double *b, int *ldb, double *beta, double *c, int *ldc) {
            BLAS(dgemm)(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, 1, 1);
        },
    };
}

int main() {
    auto lib = routines();
    const pcbphys_field_ply lower{.2, 4.2};
    pcbphys_field_spec s{};
    s.kind = PCBPHYS_FIELD_SYMMETRIC;
    s.lower = &lower;
    s.lower_count = 1;
    s.resolution = 12;
    s.height_mm = .2;
    s.copper_mm = .035;
    s.width_a_mm = .4;
    s.extent_h = 96;
    s.epsilon_0 = 8.8541878188e-12;
    s.wall_er = 1;
    pcbphys_field_result r{};
    if (pcbphys_field_abi() != 1 || pcbphys_field_solve(&s, &lib, &r)) return 1;
    std::printf("microstrip C = %.9f pF/m\n", r.c[0] * 1e12);
    if (r.strips != 1 || !(std::abs(r.c[0] * 1e12 - 123.579763) < 1e-5)) return 2;
#ifdef PCBPHYS_TEST_FACADE
    pcbphys::FieldSolver solver(lib);
    const auto line = solver.line(s, 50, 4.2);
    if (std::abs(line.c_f_m[0] - r.c[0]) > 1e-21) return 8;
    solver.solve(s);
    if (!solver.stats().hits) return 9;
    solver.clear();
    if (solver.stats().currsize) return 10;
#endif

    s.width_b_mm = .24;
    s.gap_mm = .27;
    if (pcbphys_field_solve(&s, &lib, &r) != PCBPHYS_FIELD_INVALID) return 3;
    s.kind = PCBPHYS_FIELD_FULL;
    if (pcbphys_field_solve(&s, &lib, &r)) return 4;
    std::printf("unequal pair Cm = %.9f pF/m\n", -r.c[1] * 1e12);
    if (r.strips != 2 || !(std::abs(r.c[1] * 1e12 + 7.539434) < 1e-5)) return 5;
    s.kind = PCBPHYS_FIELD_COATED;
    s.coat_mm = .015;
    s.coat_er = 3.4;
    if (pcbphys_field_solve(&s, &lib, &r)) return 6;
    std::printf("coated pair Cm = %.9f pF/m\n", -r.c[1] * 1e12);
    return std::abs(r.c[1] * 1e12 + 9.261384) < 1e-5 ? 0 : 7;
}
