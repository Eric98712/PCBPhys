/* SPDX-License-Identifier: GPL-3.0-only
 * C ABI 1 for ordinary SI. The caller supplies contiguous doubles and owns
 * all buffers. Complex numbers use interleaved [real, imaginary]. Buffers
 * may not overlap. Discard outputs on error (pcbphys_si_status).
 */
#ifndef PCBPHYS_SIGNAL_H
#define PCBPHYS_SIGNAL_H
#include "export.h"
#include "../si/pcbphys_si.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct pcbphys_signal_session pcbphys_signal_session;

typedef struct {
    uint64_t calculated, reused, joined, rebuilds, bypasses;
} pcbphys_reuse;

typedef struct {
    double dt_s, sigma_s, bandwidth_hz;
    uint32_t samples, nfft;
} pcbphys_time_grid;

typedef struct {
    double near_ohm, near_pf, far_ohm, far_pf;
} pcbphys_victim;

typedef struct {
    double period_ps, frequency_step_hz, highest_bin_hz, wrap_change_abs, precursor_max_abs;
} pcbphys_step_checks;

typedef struct {
    double max_singular_value, reciprocity_max_abs, unitarity_max_abs;
} pcbphys_signal_checks;

typedef struct {
    double min_v, max_v, uniform_mean_v, worst_at_ps, worst_signed_v, worst_abs_v;
    double mesh_v, extent_v, decimation_v, period_v, observed_change_v;
} pcbphys_window_result;

typedef struct {
    double max_through_v, max_reflected_fraction, max_differential_reflected_fraction;
    double signed_v[4]; /* NEXT, FEXT, near loaded, far loaded */
    uint32_t at[4];     /* earliest absolute peak index */
} pcbphys_peaks;

/* A null session disables reuse. Never call one session concurrently.
 * One session per grid/variant is recommended for multi-pass studies. */
PCBPHYS_API pcbphys_signal_session* pcbphys_signal_create(void);
PCBPHYS_API void pcbphys_signal_destroy(pcbphys_signal_session*);
PCBPHYS_API int pcbphys_signal_stats(const pcbphys_signal_session*, pcbphys_reuse*);

/* Field matrices [3,modes,modes] are C_vacuum, C and dielectric contribution [F/m]. */
PCBPHYS_API int pcbphys_signal_project(unsigned modes, double length_mm, double width_mm,
    double thickness_mm, double max_er, const double* fields, size_t field_count,
    pcbphys_si_line* target);
/* [frequency,4,modes,modes] in the order R,L,G,C per metre. */
PCBPHYS_API int pcbphys_signal_rlgc(const pcbphys_si_medium*, const pcbphys_si_line*,
    const double* hz, size_t count, double* output, size_t doubles);
/* Modal waves [3,frequency,modes,2] for left, through, right. */
PCBPHYS_API int pcbphys_signal_modal(pcbphys_signal_session*, const pcbphys_si_medium*,
    const pcbphys_si_line*, size_t sections, const double* hz, size_t count,
    double* output, size_t doubles);
/* Modal [3,count,modes,2] -> power waves [count,ports,ports,2].
 * Both counts below are in doubles. ports=2*modes in near/far order. */
PCBPHYS_API int pcbphys_signal_ports(unsigned modes, size_t count, const double* modal,
    size_t modal_doubles, double* output, size_t doubles);
/* Accept arbitrary 2- and 4-port matrices, including asymmetric/lossy ones.
 * The caller only interprets unitarity as a requirement on lossless lines. */
PCBPHYS_API int pcbphys_signal_inspect(unsigned ports, size_t count, const double* s,
    size_t doubles, pcbphys_signal_checks* checks);
/* window_ps = 0 selects the flight-time based default. t=0 at sample 256. */
PCBPHYS_API int pcbphys_signal_grid(double rise_ps, double delay_ps, double window_ps,
    pcbphys_time_grid*);
/* Waves per incident volt [channels,samples]. Channels 0..1 reflected and
 * through; 2..5 matched NEXT, FEXT, odd reflection and odd through; 6..7
 * optional loaded victim near and far. Pass NULL for matched victim only.
 * checks=NULL skips the half-period calculation. */
PCBPHYS_API int pcbphys_signal_step(pcbphys_signal_session*, const pcbphys_si_medium*,
    const pcbphys_si_line*, size_t sections, const pcbphys_time_grid*, const pcbphys_victim*,
    double* output, size_t doubles, pcbphys_step_checks* checks);
PCBPHYS_API int pcbphys_signal_peaks(const double* waves, size_t channels, size_t samples,
    double incident_v, pcbphys_peaks*);
/* TDR entries outside |rho| < 1-1e-9 return NaN for conversion to null. */
PCBPHYS_API int pcbphys_signal_tdr(const double* rho, size_t samples, double zref, double* output);
PCBPHYS_API int pcbphys_signal_window(const double* time_ps, const double* wave,
    const double* mesh, const double* extent, size_t samples, double period_v,
    double start_ps, double stop_ps, double scale, pcbphys_window_result*);
#ifdef __cplusplus
}
#endif
#endif
