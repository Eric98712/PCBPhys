// SPDX-License-Identifier: GPL-3.0-only
#ifndef PCBPHYS_PDN_H
#define PCBPHYS_PDN_H

#include <stdint.h>
#ifndef PCBPHYS_API
#if defined(_WIN32) && defined(PCBPHYS_STATIC)
#define PCBPHYS_API
#elif defined(_WIN32) && defined(PCBPHYS_EXPORT)
#define PCBPHYS_API __declspec(dllexport)
#elif defined(_WIN32)
#define PCBPHYS_API __declspec(dllimport)
#else
#define PCBPHYS_API __attribute__((visibility("default")))
#endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

PCBPHYS_API uint32_t pcbphys_pdn_abi(void);

// Row-major, contiguous complex doubles as [real, imaginary] pairs.
// F frequencies, P ports, spread [F,P,P] ohm, shunt [F,P] S, common [F] S.
// Result [F,P,P] ohm, maximum componentwise backward error in residual.
// Buffers must have those dimensions and may not overlap. Never reuse a
// partial output if status != 0 (1 invalid dimensions, 2 singular/nonfinite).
PCBPHYS_API int pcbphys_pdn_terminate(
    uint32_t frequencies, uint32_t ports, const double *spread,
    const double *shunt, const double *common, double *result, double *residual);

// Reusable geometry, passed by the caller. Q = P*(P+1)/2 pairs in upper
// triangle row order. Real-valued arrays stay owned by the caller.
struct pcbphys_pdn_basis {
    uint32_t ports;
    uint32_t low_count;
    uint32_t order;
    double area;
    double cutoff;
    double first_omitted;
    const double *low_k2;          // [low_count]
    const double *low_weights;     // [low_count, Q]
    const double *moments;         // [order, Q]
    const double *high_diagonal;   // [P]
    const double *omitted_energy;  // [P]
};

// Cavity expansion + termination + spatial error propagation. sheet_z and
// area_y are complex arrays [F], shunt is [F,P], result complex [F,P,P],
// truncation real [F,P,P] ohm. Status 3: band exceeds basis validity.
PCBPHYS_API int pcbphys_pdn_block(
    const struct pcbphys_pdn_basis *basis, uint32_t frequencies,
    const double *sheet_z, const double *area_y, const double *shunt,
    double *result, double *truncation, double *residual);

#ifdef __cplusplus
}
#endif
#endif
