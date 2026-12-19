/* SPDX-License-Identifier: GPL-3.0-only
 * Polygon plane-pair FEM and sampled peak sensitivities, C ABI 1.
 * All buffers are contiguous, mutually disjoint and owned by the caller.
 * Discard outputs on any nonzero status. No pointers to caller data are kept.
 */
#ifndef PCBPHYS_PLANES_H
#define PCBPHYS_PLANES_H
#include "../core/export.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum pcbphys_planes_status {
    PCBPHYS_PLANES_OK = 0, PCBPHYS_PLANES_INVALID = 1,
    PCBPHYS_PLANES_NUMERICAL = 2, PCBPHYS_PLANES_RESOURCE = 3,
    PCBPHYS_PLANES_UNRESOLVED_PEAK = 4, PCBPHYS_PLANES_PEAK_SWITCH = 5
};

PCBPHYS_API uint32_t pcbphys_planes_abi(void);

/* Supply one connected, validated conforming mesh with no holes, one row
 * per node / CCW cell. Node and port indices start at 0. Tag each whole
 * cell with its finite-area port, or -1 outside ports. The host verifies
 * the input outline and exact region coverage before meshing.
 */
typedef struct {
    size_t nodes, cells, ports, steps;
    const double *xy_mm;       /* [nodes,2] */
    size_t xy_count;
    const uint32_t *triangles; /* [cells,3] */
    size_t index_count;
    const int32_t *port;       /* [cells] */
    size_t labels;
} pcbphys_planes_mesh;

typedef struct {
    double area_m2, poisson_residual;
    size_t modes, check_modes;
    double k2[192];            /* reduced mode seeds [modes] in 1/m^2 */
} pcbphys_planes_info;

typedef struct pcbphys_planes_model pcbphys_planes_model;
/* Model is immutable. Free it once, after all concurrent solves finish. */
PCBPHYS_API int pcbphys_planes_create(const pcbphys_planes_mesh *mesh,
                                      pcbphys_planes_info *info,
                                      pcbphys_planes_model **model);
PCBPHYS_API void pcbphys_planes_destroy(pcbphys_planes_model *model);

/* Alternating real/imaginary doubles, row-major. All counts are in doubles.
 * sheet_z [F] ohms/square, area_y [F] S/m^2, shunt [F,P] S,
 * loaded and optional lower_order [F,P,P] ohms, observation then drive.
 * Use NULL,0 to skip lower_order. At most 4096 frequencies in a block.
 */
PCBPHYS_API int pcbphys_planes_solve(
    const pcbphys_planes_model *model, size_t frequencies,
    const double *sheet_z, const double *area_y, size_t each_ri,
    const double *shunt, size_t shunt_ri, double *loaded, size_t loaded_ri,
    double *lower_order, size_t lower_ri, double *residual);

/* Five freshly solved ascending frequency grids (may differ). Order:
 * x*(1-d), x*(1-d/2), x, x*(1+d/2), x*(1+d). Each array has count rows.
 * Radius includes the spatial and numerical guard. Use at most 24576 rows.
 */
typedef struct {
    size_t count;
    const double *hz, *mohm, *radius_mohm;
} pcbphys_planes_curve;

typedef struct {
    double hz, mohm, low_hz, high_hz, low_mohm, high_mohm;
} pcbphys_planes_peak;

typedef struct {
    double half_step, full_step, lower, upper; /* log slopes and empirical range */
} pcbphys_planes_slope;

typedef struct {
    pcbphys_planes_peak peaks[5];
    pcbphys_planes_slope frequency, magnitude;
} pcbphys_planes_change;

/* Reject an unresolved, boundary, ambiguous or switched dominant peak.
 * A slope whose interval contains zero cannot establish a direction.
 */
PCBPHYS_API int pcbphys_planes_sensitivity(
    const pcbphys_planes_curve *curves, size_t count, double fraction,
    pcbphys_planes_change *out);

#ifdef __cplusplus
}
#endif
#endif
