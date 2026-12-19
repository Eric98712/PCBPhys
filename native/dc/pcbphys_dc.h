/* SPDX-License-Identifier: GPL-3.0-only
 * Isothermal, passive P1 sheet / cylindrical shell conduction, ABI 1.
 * Zero-based indices and row-major arrays. Every pointer must remain valid for
 * the declared number of elements. Outputs must be disjoint from one another
 * and from inputs. Calls retain no input data. Discard all numeric outputs on
 * failure. Views with zero length may use a null pointer.
 */
#ifndef PCBPHYS_DC_H
#define PCBPHYS_DC_H
#include "../core/export.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum pcbphys_dc_status {
    PCBPHYS_DC_OK = 0,
    PCBPHYS_DC_INVALID = 1,
    PCBPHYS_DC_NUMERICAL = 2,
    PCBPHYS_DC_LIMIT = 3,
    PCBPHYS_DC_OPEN_PORT = 4,
    PCBPHYS_DC_OPEN_OBSERVATION = 5,
    PCBPHYS_DC_IDLE_OBSERVATION = 6,
    PCBPHYS_DC_OPEN_KELVIN = 7,
    PCBPHYS_DC_SHORT_PORT = 8,
    PCBPHYS_DC_NONMANIFOLD = 9
};

typedef struct {
    double *data;
    size_t count; /* number of doubles, not bytes */
} pcbphys_dc_buffer;

/* The mesh uses geometric vertex IDs. dof[] maps tied vertices to the same
 * voltage. Basis gradients in 1/mm, areas in mm^2. Material arrays contain
 * either one value for the entire mesh or one value per face.
 */
typedef struct {
    size_t vertices, faces, materials;
    const int64_t *triangles; /* [faces,3] */
    const int64_t *dof;       /* [vertices] */
    const double *grad;       /* [faces,3,2] */
    const double *area;       /* [faces] */
    const double *sheet_s, *rho_ohm_m; /* [materials] */
} pcbphys_dc_mesh;

typedef struct {
    size_t count;
    const int64_t *dof;
    const double *weight; /* normalized, nonnegative */
} pcbphys_dc_tap;

typedef struct {
    pcbphys_dc_tap positive, negative;
    int64_t kelvin_link; /* -1 unless referencing a lumped resistor */
    double reference_ohm; /* ignored if no Kelvin reference */
} pcbphys_dc_pair;

typedef struct {
    size_t count;
    const int64_t *faces; /* planar triangle indices under this electrode */
    int64_t terminal;     /* independent voltage DOF */
    double ohm_mm2;       /* specific contact resistance */
} pcbphys_dc_interface;

/* A null wall denotes an axial lumped via or a resistor. Otherwise the
 * periodic, unrolled wall mesh shares rim DOFs with the sheets. Its axial
 * resistance still determines total current from the mean rim drop. */
typedef struct {
    int64_t a, b;
    double ohm;
    const pcbphys_dc_mesh *wall;
    pcbphys_dc_tap mean_a, mean_b;
} pcbphys_dc_link;

typedef struct {
    size_t dofs, layers, drives, observations, interfaces, links;
    const pcbphys_dc_mesh *mesh;
    const int32_t *layer; /* [mesh->faces] */
    const pcbphys_dc_pair *drive, *observe;
    const pcbphys_dc_interface *contact;
    const pcbphys_dc_link *link;
} pcbphys_dc_input;

typedef struct {
    pcbphys_dc_buffer voltage; /* [dofs,drives] unit excitations */
    pcbphys_dc_buffer z;       /* [drives,drives] ohm */
    pcbphys_dc_buffer h;       /* [observations,drives] ohm */
    pcbphys_dc_buffer branch;  /* [links,drives] A/A */
    pcbphys_dc_buffer kelvin;  /* [observations,drives] ohm, zero if absent */
    /* Grams have shape [number of groups,drives,drives], W/A^2.
     * Wall groups follow link order with all lumped links omitted. */
    pcbphys_dc_buffer layer_loss, interface_loss, wall_loss;
    int32_t *component; /* [dofs] */
    size_t component_count; /* provided capacity */
    size_t problem_index;   /* offending drive / observation on errors 4..8 */
    size_t components, driven, unknowns, matrix_nnz, refinements;
    double initial_residual, max_kcl, power_mismatch, reciprocity_mismatch;
    double min_eigenvalue, min_resistance;
    int32_t passed; /* algebraic checks only, independent of mesh convergence */
} pcbphys_dc_output;

PCBPHYS_API int pcbphys_dc_solve(const pcbphys_dc_input *job, pcbphys_dc_output *out);

/* Nested P1 mesh. Shared edge midpoints are numbered in lexicographic
 * vertex-pair order. new_xy_mm needs at most min(limit,vertices+3*faces)
 * coordinate pairs. A shorter buffer must accommodate the actual vertex
 * count. triangle_capacity counts individual int64_t values, at least 12*faces.
 * PCBPHYS_DC_LIMIT indicates that the refined mesh exceeded the node budget. */
PCBPHYS_API int pcbphys_dc_refine(
    size_t vertices, size_t faces, size_t limit, const double *xy_mm,
    const int64_t *triangles, pcbphys_dc_buffer new_xy_mm,
    int64_t *children, size_t triangle_capacity, size_t *new_vertices);

/* Reconstruct a load case on either the sheet or one wall. voltage is
 * [dofs,drives] from pcbphys_dc_solve; amps is [drives]. */
PCBPHYS_API int pcbphys_dc_fields(
    const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
    const double *voltage, const double *amps,
    pcbphys_dc_buffer potential_v, /* [vertices] */
    pcbphys_dc_buffer j_a_per_mm2, /* [faces,2] */
    pcbphys_dc_buffer loss_w);     /* [faces] */

/* Complementary stream solve for a single sheet, with the caller's stream
 * DOF mapping (including insulating hole ties) and Dirichlet arc data.
 * values: [fixed_count,drives]. Returns an upper power Gram [drives,drives].
 * The caller must check admissibility of the stream boundary conditions. */
PCBPHYS_API int pcbphys_dc_upper(
    const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
    size_t fixed_count, const int64_t *fixed, const double *values,
    pcbphys_dc_buffer gram);

typedef struct {
    int64_t face, left, right, port; /* face = -1 if all jumps vanish */
    double contribution;
} pcbphys_dc_edge;

/* Interior flux-jump diagnostic for the planar mesh, skipping ideal ties.
 * xy_mm: [vertices,2], voltage: [dofs,drives], z: [drives,drives]. */
PCBPHYS_API int pcbphys_dc_flux(
    const pcbphys_dc_mesh *mesh, size_t dofs, size_t drives,
    const double *xy_mm, const double *voltage, const double *z,
    pcbphys_dc_buffer per_port, pcbphys_dc_edge *worst);

#ifdef __cplusplus
}
#endif
#endif
