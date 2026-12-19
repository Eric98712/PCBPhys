/* SPDX-License-Identifier: GPL-3.0-only
 * Matched passive channel ABI 1. All storage is owned by the caller. Each
 * call is independent. Buffers must be distinct and valid for their declared
 * element counts. No pointers are retained. Ignore outputs on error.
 */
#ifndef PCBPHYS_SI_H
#define PCBPHYS_SI_H
#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(PCBPHYS_EXPORT)
#define PCBPHYS_SI_API __declspec(dllexport)
#elif defined(__GNUC__) && !defined(_WIN32)
#define PCBPHYS_SI_API __attribute__((visibility("default")))
#else
#define PCBPHYS_SI_API
#endif
#ifdef __cplusplus
extern "C" {
#endif

enum pcbphys_si_status {
    PCBPHYS_SI_OK = 0,
    PCBPHYS_SI_INVALID = 1,
    PCBPHYS_SI_NUMERICAL = 2,
    PCBPHYS_SI_SAMPLING = 3,
    PCBPHYS_SI_BANDWIDTH = 4,
    PCBPHYS_SI_RESOURCE = 5
};

/* Modes are [single] or [even, odd]. Each pair must have mirror symmetry.
 * L is external inductance. Csub is the dielectric energy contribution to C.
 * Inactive slots must be zero. */
typedef struct {
    double length_mm, width_mm, thickness_mm;
    double l_h_m[2], c_f_m[2], csub_f_m[2];
} pcbphys_si_line;

typedef struct {
    double reference_ohm; /* per conductor, real and positive */
    double rho_ohm_m, return_factor, tan_delta, reference_hz, low_hz, high_hz;
    uint32_t modes, faces; /* faces=0 and zero loss fields for a lossless channel */
} pcbphys_si_medium;

typedef struct {
    double bitrate_bps, rise_ps, incident_v; /* 10-90%, full swing */
    uint32_t min_samples_per_ui;
} pcbphys_si_drive;

typedef struct {
    double spacing_hz, tail_fraction;
    uint32_t samples_per_ui, bins, lower_bins; /* positive harmonics, excluding DC */
} pcbphys_si_plan;

typedef struct {
    double nominal_ohm, mesh_ohm, extent_ohm, flight_ps;
} pcbphys_si_section;

typedef struct {
    double waveform_v, height_v, signed_height_v, width_ui;
} pcbphys_si_change;

typedef struct {
    double min_high_v, max_low_v, left_ui, right_ui; /* left/right unused for missed_bits > 0 */
    double nominal_flight_ps, dc_transmission, period_mean_v;
    double max_singular_value, unitarity_max_abs; /* unitarity only for lossless channels */
    double mesh_s_change_abs, extent_s_change_abs;
    pcbphys_si_change change[5]; /* mesh, extent, lower bandwidth, even and odd sampling */
    uint32_t min_high_bit, max_low_bit, missed_bits;
} pcbphys_si_result;

PCBPHYS_SI_API uint32_t pcbphys_si_abi(void);
PCBPHYS_SI_API int pcbphys_si_make_plan(const pcbphys_si_drive *drive, pcbphys_si_plan *plan);

/* S[frequency][out][in][real,imag], order near1, (near2), far1, (far2).
 * n_frequency is 1..65536. s_count is in doubles, exactly 8*modes^2*n_frequency. */
PCBPHYS_SI_API int pcbphys_si_network(
    const pcbphys_si_medium *medium, const pcbphys_si_line *lines, size_t n_lines,
    const double *frequency_hz, size_t n_frequency, double *s, size_t s_count);

/* Three consecutive blocks of n_sections (1..128) lines: nominal, coarser
 * mesh and smaller extent, with identical physical dimensions and orientation.
 * n_lines must equal 3*n_sections. period_count must be 127*plan.samples_per_ui.
 * The central sample is at the nominal flight time plus half a bit interval. */
PCBPHYS_SI_API int pcbphys_si_eye(
    const pcbphys_si_medium *medium, const pcbphys_si_line *lines, size_t n_lines,
    const pcbphys_si_drive *drive, pcbphys_si_result *result,
    pcbphys_si_section *sections, size_t n_sections, double *period_v, size_t period_count);

#ifdef __cplusplus
}
#endif
#endif
