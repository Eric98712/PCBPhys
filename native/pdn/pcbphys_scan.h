// SPDX-License-Identifier: GPL-3.0-only
// Optional adaptive scan extension to pcbphys_pdn_abi() == 2.
#ifndef PCBPHYS_SCAN_H
#define PCBPHYS_SCAN_H

#include "pcbphys_pdn.h"

#ifdef __cplusplus
extern "C" {
#endif

// Return 0 for a completed computation, including an inconclusive verdict.
// 1 malformed input, 2 unexpected failure, 3 allocation failed. Model limits:
// 10 thin gap, 11 spatial modes, 12 frequency count, 13 search count,
// 14 resonance seeds, 15 numerical solve, 16 reciprocity/passivity/residual.
// On a nonzero return ignore all output. Exceptions never cross the C boundary.
PCBPHYS_API uint32_t pcbphys_pdn_scan_abi(void);

struct pcbphys_scan_plane {
    double x_mm, y_mm, width_mm, height_mm, gap_mm, er, loss_tangent;
    double power_copper_um, return_copper_um, rho_ohm_m;
};

struct pcbphys_scan_port {
    double x_mm, y_mm, width_mm, height_mm; // centre and dimensions
};

struct pcbphys_scan_shunt {
    uint32_t port;
    double r_mohm, l_nh, c_nf; // c_nf = 0 means source-off RL
};

struct pcbphys_scan_probe {
    uint32_t observe, drive, knot_count;
    // A positive count means log-log [Hz, mOhm] pairs. With no knots,
    // a positive step_a specifies [budget_mV, step_A]. Otherwise value is mOhm.
    const double* knots;
    double value, step_a;
};

struct pcbphys_scan_summary {
    uint32_t decision; // 0 = pass, 1 = fail, 2 = inconclusive
    uint32_t peak, worst, ambiguous;
    int32_t witness;  // frequency index of a confirmed excess, -1 if none
    double change;
};

struct pcbphys_scan_result {
    uint32_t points, probes, base_points, iterations, low_count, nx, ny;
    double max_residual, reciprocity_ohm, last_change, adjacent_drop, ratio_increase;
    const double* hz; // [points], increasing
    // [points,probes,4] real, imaginary, spatial bound and target, all in mOhm.
    // A positive infinite bound means that truncation is unresolved.
    const double* samples;
    const struct pcbphys_scan_summary* summaries; // [probes]
    void* storage; // owned by the library until pcbphys_pdn_scan_free()
};

struct pcbphys_scan_model;

// All input arrays are caller-owned and only borrowed for the duration of the
// call. Set *out to NULL before creating a model. A model can service
// concurrent scans. Release after the last call.
PCBPHYS_API int pcbphys_pdn_model_new(
    const struct pcbphys_scan_plane* plane, const struct pcbphys_scan_port* ports,
    uint32_t port_count, double stop_hz, uint32_t modes, struct pcbphys_scan_model** out);

PCBPHYS_API void pcbphys_pdn_model_free(struct pcbphys_scan_model* model);

// Pass a zero-initialized result. Each successful call returns an independent
// snapshot. Free the snapshot before reusing the result or unloading the library.
PCBPHYS_API int pcbphys_pdn_scan(
    const struct pcbphys_scan_model* model, const struct pcbphys_scan_shunt* shunts,
    uint32_t shunt_count, const struct pcbphys_scan_probe* probes, uint32_t probe_count,
    double start_hz, uint32_t points_per_decade, double peak_rtol, struct pcbphys_scan_result* out);

PCBPHYS_API void pcbphys_pdn_scan_free(struct pcbphys_scan_result* out);

#ifdef __cplusplus
}
#endif
#endif
