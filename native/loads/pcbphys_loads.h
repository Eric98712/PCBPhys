/* SPDX-License-Identifier: GPL-3.0-only
 * Unknown-load API, version 1. Buffers are independent, contiguous, owned by
 * the caller. A count with suffix _ri is a count of doubles, alternating
 * real, imaginary. Dimensions use row-major order. No pointer is retained.
 * On any nonzero status discard all output. The detail buffer is optional.
 */
#ifndef PCBPHYS_LOADS_H
#define PCBPHYS_LOADS_H
#include "../core/export.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum pcbphys_loads_status {
    PCBPHYS_LOADS_OK = 0,
    PCBPHYS_LOADS_INVALID = 1,
    PCBPHYS_LOADS_NUMERICAL = 2,
    PCBPHYS_LOADS_RESOURCE = 3,
    PCBPHYS_LOADS_SUBDIVISION = 4,
    PCBPHYS_LOADS_TIME_SCREEN = 5
};

PCBPHYS_API uint32_t pcbphys_loads_abi(void);

/* All four-port matrices below are [near1, near2, far1, far2], S[out,in].
 * A 1 V open-circuit source drives near1. receiver is 1 or 3 (zero-based).
 * The other victim port and far1 have known parallel shunts. */
typedef struct {
    double reference_ohm, source_ohm, far1_ohm, far1_pf, other_ohm, other_pf;
    uint32_t receiver;
} pcbphys_loads_fixed;

/* At each frequency b_receiver = beta + alpha * a_receiver.
 * f[count] is increasing; S[variants,count,4,4], alpha/beta[variants,count].
 * checks[2] is the largest fixed condition number and residual. */
PCBPHYS_API int pcbphys_loads_reduce(
    const pcbphys_loads_fixed* fixed, const double* frequency_hz, size_t count,
    size_t variants, const double* s, size_t s_ri, double* alpha, double* beta,
    size_t each_ri, double* checks, char* detail, size_t detail_size);

/* For load proofs, order is nominal, coarse, smaller field domain. All
 * grids contain interleaved frequency midpoints at odd indices. */
typedef struct {
    size_t count, each_ri;
    double reference_ohm;
    const double *frequency_hz, *alpha, *beta;
} pcbphys_loads_network;

typedef struct {
    double peak, frequency_hz, transfer_ri[2], pf, reflection_ri[2];
} pcbphys_loads_point;

typedef struct {
    pcbphys_loads_point worst, low, high;  /* low = matched for passive disk */
    double mesh, extent, margin, midpoint_increase;
} pcbphys_loads_scan;

/* r_ohm = 0 omits the resistive branch. The additional curve is complex
 * [3, count] with rows n, u, v in H(C) = n / (u + C * v), C in pF. */
PCBPHYS_API int pcbphys_loads_rc(
    const pcbphys_loads_network* input, double r_ohm, double lo_pf, double hi_pf,
    double* curve, size_t curve_ri, pcbphys_loads_scan* out, char* detail, size_t detail_size);
PCBPHYS_API int pcbphys_loads_disk(
    const pcbphys_loads_network* input, double radius, pcbphys_loads_scan* out,
    char* detail, size_t detail_size);

typedef struct {
    size_t count, each_ri;
    double field;  /* mesh + extent */
    const double *frequency_hz, *n, *u, *v;
} pcbphys_loads_curve;

/* Lower/upper sampled peak enclosure over [lo,hi] plus the peak at lo. */
PCBPHYS_API int pcbphys_loads_window(
    const pcbphys_loads_curve* curve, double lo_pf, double hi_pf, double* bounds,
    pcbphys_loads_point* point, char* detail, size_t detail_size);

typedef struct {
    pcbphys_loads_point baseline, candidate;
    double lower, upper;
    int32_t sign; /* -1 lower or +1 higher, candidate relative to baseline */
} pcbphys_loads_witness;

typedef struct {
    pcbphys_loads_witness witnesses[2];
    double lower, upper;
    uint32_t checked, resolved, unresolved, witness_count;
    int32_t sign; /* zero is unresolved, two witnesses indicate a reversal */
} pcbphys_loads_pair;

PCBPHYS_API int pcbphys_loads_compare_rc(
    const pcbphys_loads_curve* left, const pcbphys_loads_curve* right,
    double lo_pf, double hi_pf, uint32_t budget, pcbphys_loads_pair* out,
    char* detail, size_t detail_size);

typedef struct {
    double upper, critical_hz, nominal;  /* only if unresolved == 0 */
    uint32_t unresolved;
} pcbphys_loads_factor;

typedef struct {
    pcbphys_loads_factor forward, reverse;
    uint32_t positive, dc_tie;
    int32_t sign; /* -1 never higher, +1 never lower, 0 unresolved */
} pcbphys_loads_dominance;

PCBPHYS_API int pcbphys_loads_compare_disk(
    const pcbphys_loads_network* left, const pcbphys_loads_network* right,
    double radius, pcbphys_loads_dominance* out, char* detail, size_t detail_size);

/* Continuous far-end C search, independent of the phasor comparison above.
 * Each spectrum [bins,4,4] uses k/(nfft*dt_s) starting at DC. Time knots in
 * ps run from -4 rise times at index 0, with 64 samples per rise. The
 * half-period check uses every other nominal frequency sample. */
typedef struct {
    size_t nfft, bins, samples, each_ri;
    const double *times_ps, *nominal, *coarse, *smaller;
    double dt_s, sigma_s, rise_ps, incident_v, reference_ohm;
    double near_ohm, near_pf, far_ohm, lo_pf, nominal_pf, hi_pf;
    double start_ps, stop_ps, wrap_floor, step_atol, resolution_v;
    uint32_t far_port, max_intervals;
} pcbphys_loads_transient;

typedef struct {
    double pf, peak_v, change_v, time_ps;
} pcbphys_loads_sample;

typedef struct {
    double lo_pf, hi_pf, residual_v, upper_v, guarded_v, screen;
} pcbphys_loads_interval;

typedef struct {
    double determinant_floor, peak_lower_v, peak_upper_v, screened_floor_v;
    double screened_ceiling_v, time_screen_max;
    uint32_t intervals, peak_index, screened_index;
} pcbphys_loads_range;

/* Allocate max_intervals + 1 points, max_intervals intervals. On success
 * read out->intervals + 1 points, sorted by increasing capacitance. */
PCBPHYS_API int pcbphys_loads_caprange(
    const pcbphys_loads_transient* input, pcbphys_loads_sample* points, size_t point_count,
    pcbphys_loads_interval* intervals, size_t interval_count, pcbphys_loads_range* out,
    char* detail, size_t detail_size);

#ifdef __cplusplus
}
#endif
#endif
