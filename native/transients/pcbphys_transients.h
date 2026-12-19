/* SPDX-License-Identifier: GPL-3.0-only
 * ABI 1. All arrays are row major, disjoint, counts in doubles. On failure
 * discard the outputs. No retained pointers. No global numerical state.
 */
#ifndef PCBPHYS_TRANSIENTS_H
#define PCBPHYS_TRANSIENTS_H
#include "../core/export.h"
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

PCBPHYS_API uint32_t pcbphys_transients_abi(void);

/* R and L are reciprocal positive semidefinite [ports,ports] matrices
 * referred to the same remote ground. Current [intervals,ports,4] is the
 * ascending power series in local time u = (t - t0)/dt, 0 <= u <= 1.
 * Output: voltage in the same basis and extrema [min,umin,max,umax] for
 * each interval, including one-sided limits on both sides of a corner.
 * Status: 0 success, 1 invalid argument/passivity, 2 numerical error.
 */
PCBPHYS_API int pcbphys_transients_bounce(
    size_t ports, size_t intervals, const double *r_mohm, const double *l_nh,
    size_t matrix_count, const double *dt_ns, size_t dt_count,
    const double *current_a, size_t coefficients, double *voltage_mv,
    size_t voltage_count, double *extrema, size_t extrema_count);

/* Free-space far zone transfer for a prescribed uniform line current.
 * Vertices and observer are absolute board coordinates. The host checks
 * closure / effective length, electrical size and far-field applicability.
 * Result [frequencies,3,2] = XYZ E field per ampere, real then imaginary.
 * Phasors use exp(+jwt). Status codes as above.
 */
PCBPHYS_API int pcbphys_transients_radiation(
    size_t vertices, const double *xyz_mm, size_t coordinates,
    const double *observer_mm, size_t observer_count,
    const double *hz, size_t frequencies, double *e_per_a, size_t field_count);

/* Passive two-terminal models in SI units. kind: 0 resistance, 1 series
 * RL, 2 series RLC, 3 parallel RC. Set unused values to zero. Z[f,2]
 * stores real and imaginary ohms. A series capacitor excludes DC.
 */
PCBPHYS_API int pcbphys_transients_impedance(
    uint32_t kind, double r_ohm, double l_h, double c_f,
    const double *hz, size_t frequencies, double *z, size_t count);

/* Fourier coefficients of one period. knots_ns[intervals+1] starts at 0.
 * amps[intervals,4] uses the same polynomial basis as bounce, for one drive.
 * order[tones] contains positive integer harmonics. Output [tones,2] stores
 * complex RMS amperes using exp(+jwt), not peak values or FFT bin powers.
 */
PCBPHYS_API int pcbphys_transients_spectrum(
    size_t intervals, const double *knots_ns, size_t knots,
    const double *amps, size_t coefficients, const uint32_t *order, size_t tones,
    double *rms, size_t count);

#ifdef __cplusplus
}
#endif
#endif
