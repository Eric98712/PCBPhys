/* SPDX-License-Identifier: GPL-3.0-only
 * Lossless 4-port path with unequal strips and separate leads. Each buffer
 * belongs to the caller. No overlap. Sizes are elements, never bytes.
 * Matrix order is [row,column] and complex values are [real,imaginary].
 * See pcbphys_si_status for return codes. Discard all results on failure.
 */
#ifndef PCBPHYS_COUPLING_H
#define PCBPHYS_COUPLING_H
#include "pcbphys_signal.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct pcbphys_coupling_session pcbphys_coupling_session;

typedef struct {
    double voltage[4], current[4], seconds[2];
    double l[4], cap[4];  /* normalized L/R and R*C, s/m */
    double length_m;     /* zero for separate leads */
} pcbphys_pair_modes;

/* Couple two equal-length leads if paired=1, or treat distinct-length
 * leads independently if paired=0. diagonal=1 disables mutual terms in
 * the reciprocity test problem. Each matrix contains four doubles. */
PCBPHYS_API int pcbphys_coupling_modes(const double* inductance_h_m, const double* capacitance_f_m,
    double first_mm, double second_mm, double reference_ohm, double max_er,
    unsigned paired, unsigned diagonal, pcbphys_pair_modes*);

/* A session caches a single frequency grid. Serialize access to each handle.
 * A null session disables reuse. Session pointers cannot be shared across DLLs. */
PCBPHYS_API pcbphys_coupling_session* pcbphys_coupling_create(void);
PCBPHYS_API void pcbphys_coupling_destroy(pcbphys_coupling_session*);
PCBPHYS_API int pcbphys_coupling_stats(const pcbphys_coupling_session*, pcbphys_reuse*);

/* Output [count,4,4,2]. Port order near1,near2,far1,far2. */
PCBPHYS_API int pcbphys_coupling_scatter(pcbphys_coupling_session*, const pcbphys_pair_modes*,
    size_t sections, const double* hz, size_t count, double* output, size_t doubles);

/* Spectrum [count,4,4,2] and selected receiving ports (1 or 3), drive 0.
 * terms [sections,count,2,2] electric/magnetic, real/imag. checks[2] is
 * the absolute reconstruction and terminal-wave residual respectively. */
PCBPHYS_API int pcbphys_coupling_decompose(const pcbphys_pair_modes* chain,
    const pcbphys_pair_modes* diagonal, size_t sections, const double* hz, size_t count,
    const double* spectrum, size_t spectrum_doubles, const uint32_t* ports,
    double* terms, size_t term_doubles, double* checks);

#ifdef __cplusplus
}
#endif
#endif
