/* SPDX-License-Identifier: GPL-3.0-only
 * PCBPhys field ABI 1. All storage is owned by the caller. No allocations
 * cross this boundary, and there is no global linear algebra configuration.
 */
#ifndef PCBPHYS_FIELD_H
#define PCBPHYS_FIELD_H
#include "../core/export.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Trusted LP64 (32-bit BLAS integers), column-major C-callable routines.
 * Use wrappers if the Fortran ABI requires hidden character lengths.
 * Each function and the containing table must stay valid during the call.
 */
typedef struct {
    void (*potrf)(char *, int *, double *, int *, int *);
    void (*potrs)(char *, int *, int *, double *, int *, double *, int *, int *);
    void (*trtrs)(char *, char *, char *, int *, int *, double *, int *, double *, int *, int *);
    void (*gesdd)(char *, int *, int *, double *, int *, double *, double *, int *, double *,
                  int *, double *, int *, int *, int *);
    void (*gemm)(char *, char *, int *, int *, int *, double *, double *, int *, double *, int *,
                 double *, double *, int *);
} pcbphys_field_lapack;

enum pcbphys_field_kind {
    PCBPHYS_FIELD_SYMMETRIC = 1, /* Single or equal-width pair, half-domain, C0/C/Csub */
    PCBPHYS_FIELD_FULL = 2,      /* Two arbitrary strips, full domain, C0/C */
    PCBPHYS_FIELD_COATED = 3     /* Coating correction: one or two strips, C only */
};
enum pcbphys_field_status {
    PCBPHYS_FIELD_OK = 0,
    PCBPHYS_FIELD_INVALID = 1,
    PCBPHYS_FIELD_NUMERICAL = 2,
    PCBPHYS_FIELD_RESOURCE = 3
};

typedef struct {
    double height_mm, er;
} pcbphys_field_ply;

typedef struct {
    uint32_t kind, resolution; /* P2 grading order 4..48 (4..32 for full/coated) */
    uint32_t lower_count, upper_count; /* 1..64 and 0..64 respectively */
    const pcbphys_field_ply *lower, *upper; /* From trace outwards; upper_count=0 means air */
    double width_a_mm, width_b_mm, gap_mm; /* Single: width_b_mm=gap_mm=0 */
    double height_mm, copper_mm;          /* height_mm = total lower dielectric */
    double wall_er;                        /* 1 for air, explicit for buried line */
    double extent_h, epsilon_0;            /* 6..96 times min gap, F/m in vacuum */
    double coat_mm, coat_er;               /* Both zero unless COATED */
} pcbphys_field_spec;

typedef struct {
    uint32_t strips, x_nodes, layered; /* Mirror case reports half-domain node count */
    double c0[4], c[4], csub[4];      /* row-major, F/m; inactive entries/matrices zero */
    double charge_balance_rel, energy_charge_rel, interface_residual_rel;
} pcbphys_field_result;

PCBPHYS_API uint32_t pcbphys_field_abi(void);
/* All buffers must be distinct. Ignore the result on a nonzero return. */
PCBPHYS_API int pcbphys_field_solve(const pcbphys_field_spec *spec,
                                    const pcbphys_field_lapack *lapack,
                                    pcbphys_field_result *result);

/* Check two Maxwell matrices in F/m (row major) and return L=C0^-1/c^2 in
 * H/m. This operation also handles independent leads and coated sections,
 * where C0 and C may come from separate field solves. */
PCBPHYS_API int pcbphys_field_inductance(const double c0[4], const double c[4], double l[4]);

/* Optional host-owned LRU. Keys contain unrounded normalized coordinates,
 * boundary types, and the inputs used by the cached transform. The byte limit
 * covers keys and numerical arrays (up to 256 entries, excluding list nodes).
 * Function pointers are copied and must remain valid until destroy. Concurrent
 * solves and clears are allowed. Do not destroy during any operation. */
typedef struct pcbphys_field_cache pcbphys_field_cache;
typedef struct {
    uint64_t hits, misses, maxsize, currsize, bytes, max_bytes, evictions;
    uint64_t mode_hits, face_hits, vacuum_hits;
} pcbphys_field_cache_stats;

PCBPHYS_API int pcbphys_field_cache_create(const pcbphys_field_lapack *lapack,
                                           uint64_t max_bytes, pcbphys_field_cache **cache);
PCBPHYS_API void pcbphys_field_cache_destroy(pcbphys_field_cache *cache);
PCBPHYS_API int pcbphys_field_cache_info(pcbphys_field_cache *cache,
                                         pcbphys_field_cache_stats *stats);
PCBPHYS_API int pcbphys_field_cache_clear(pcbphys_field_cache *cache);
PCBPHYS_API int pcbphys_field_solve_cached(const pcbphys_field_spec *spec,
                                           pcbphys_field_cache *cache,
                                           pcbphys_field_result *result);

#ifdef __cplusplus
}
#endif
#endif
