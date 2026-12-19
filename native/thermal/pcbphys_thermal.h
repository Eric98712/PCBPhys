/* SPDX-License-Identifier: GPL-3.0-only
 * Steady, grounded thermal conductance network. ABI 1.
 * The handle owns its factorization and retains no input buffers.
 * Use one handle per thread. On failure disregard all output values.
 */
#ifndef PCBPHYS_THERMAL_H
#define PCBPHYS_THERMAL_H
#include "../core/export.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct pcbphys_thermal_model pcbphys_thermal_model;

enum pcbphys_thermal_status {
    PCBPHYS_THERMAL_OK = 0,
    PCBPHYS_THERMAL_INVALID = 1,
    PCBPHYS_THERMAL_NUMERICAL = 2,
    PCBPHYS_THERMAL_LIMIT = 3,
    PCBPHYS_THERMAL_UNANCHORED = 4
};

PCBPHYS_API uint32_t pcbphys_thermal_abi(void);

/* a, b and conductance have edges entries. Nodes are zero-based.
 * Each undirected edge has positive W/K. sink[nodes] is the nonnegative
 * conductance to a common ambient. Every component needs a positive sink.
 * Initialize *model to NULL. Up to 131072 nodes and 6 edges per node on
 * average. Parallel edges add. Zero edges permits null edge buffers.
 */
PCBPHYS_API int pcbphys_thermal_create(size_t nodes, size_t edges,
    const int64_t *a, const int64_t *b, const double *conductance,
    const double *sink, pcbphys_thermal_model **model);

/* Arrays are row-major [cases, nodes], power in W, rise above ambient in K.
 * Up to 64 cases, 4194304 values. Counts in doubles. Do not alias buffers.
 */
PCBPHYS_API int pcbphys_thermal_solve(const pcbphys_thermal_model *model,
    size_t cases, const double *power, size_t power_count,
    double *rise, size_t rise_count);

PCBPHYS_API void pcbphys_thermal_destroy(pcbphys_thermal_model *model);

/* Partition straight P1 triangles into nonempty overlaps with a rectangular
 * grid. xy_mm is [triangles,3,2]. The strictly increasing edge arrays have
 * nx+1 and ny+1 entries. The grid must cover every triangle. All three output
 * arrays need capacity elements. On success *used entries have been written,
 * grouped by triangle. Cell index is j * nx + i. Counts are bounded at
 * 500000 triangles, 131072 cells and 3000000 candidate intersections.
 */
PCBPHYS_API int pcbphys_thermal_project(size_t triangles, const double *xy_mm,
    size_t nx, size_t ny, const double *x_mm, const double *y_mm,
    size_t capacity, int64_t *triangle, int64_t *cell, double *area_mm2, size_t *used);

#ifdef __cplusplus
}
#endif
#endif
