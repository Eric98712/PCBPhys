/* SPDX-License-Identifier: GPL-3.0-only
 * Exercise the public ABI with no interpreter, board parser or fixture files.
 */
#include "../pcbphys_loads.h"
#include <math.h>
#include <stdio.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "load ABI check failed at line %d: %s\n", __LINE__, #condition); \
        return 1; \
    } \
} while (0)

static int frequency(void) {
    const pcbphys_loads_fixed fixed = {50, 50, 50, 0, 50, 0, 3};
    const double hz[3] = {0, 5e8, 1e9};
    double s[3 * 3 * 16 * 2] = {0}, a[18], b[18], weak[18], checks[2];
    double x[18], y[18], bounds[2];
    pcbphys_loads_network left = {3, 18, 50, hz, a, b};
    pcbphys_loads_network right = {3, 18, 50, hz, a, weak};
    pcbphys_loads_curve first = {3, 6, 0, hz, x, x + 6, x + 12};
    pcbphys_loads_curve second = {3, 6, 0, hz, y, y + 6, y + 12};
    pcbphys_loads_scan scan;
    pcbphys_loads_point point;
    pcbphys_loads_pair pair;
    pcbphys_loads_dominance disk;
    char detail[128];
    size_t i;

    CHECK(pcbphys_loads_abi() == 1);
    for (i = 0; i < 9; ++i) {
        if (i % 3 == 0) continue;
        s[i * 32 + 24] = 0.2; /* S[far2,near1] */
        s[i * 32 + 31] = 0.5; /* Im S[far2,far2] */
    }
    CHECK(pcbphys_loads_reduce(&fixed, hz, 3, 3, s, 287, a, b, 18, checks,
                               detail, sizeof detail) == PCBPHYS_LOADS_INVALID);
    CHECK(detail[0] != 0);
    CHECK(!pcbphys_loads_reduce(&fixed, hz, 3, 3, s, 288, a, b, 18, checks,
                                detail, sizeof detail));
    CHECK(!detail[0] && checks[0] == 1 && checks[1] == 0);
    for (i = 0; i < 18; ++i) weak[i] = b[i] / 2;
    CHECK(!pcbphys_loads_rc(&left, 0, 0, 5, x, 18, &scan, detail, sizeof detail));
    /* H = 0.2 / [(1 - j/2) + (-1/2 + j)*omega*50*C].
     * Minimum denominator at omega*50*C = 0.8, magnitude sqrt(0.45). */
    CHECK(scan.worst.frequency_hz == 1e9 && scan.margin > 0);
    CHECK(fabs(scan.worst.pf - 2.5464790894703255) < 1e-12);
    CHECK(fabs(scan.worst.peak - 0.29814239699997197) < 1e-12);
    CHECK(scan.worst.peak > scan.low.peak && scan.worst.peak > scan.high.peak);
    CHECK(!pcbphys_loads_window(&first, 0, 5, bounds, &point, detail, sizeof detail));
    CHECK(bounds[0] <= point.peak && point.peak <= bounds[1]);
    CHECK(bounds[1] >= scan.worst.peak);
    CHECK(!pcbphys_loads_rc(&right, 0, 0, 5, y, 18, &scan, detail, sizeof detail));
    CHECK(!pcbphys_loads_compare_rc(&first, &second, 0, 5, 255, &pair, detail, sizeof detail));
    CHECK(pair.sign == -1 && pair.unresolved == 0 && pair.witness_count == 1);
    CHECK(!pcbphys_loads_disk(&left, 1, &scan, detail, sizeof detail));
    CHECK(scan.worst.peak >= scan.low.peak);
    CHECK(!pcbphys_loads_compare_disk(&left, &right, 1, &disk, detail, sizeof detail));
    CHECK(disk.sign == -1 && disk.dc_tie && disk.positive == 2);
    CHECK(disk.forward.upper >= 0.5 && disk.forward.upper < 0.500000001);
    CHECK(pcbphys_loads_compare_disk(&left, &right, 1.01, &disk, NULL, 0) ==
          PCBPHYS_LOADS_INVALID);
    return 0;
}

static int transient(void) {
    /* A matched, isolated victim. Check zero coupling, closed time windows,
     * adaptive coverage and rejection of insufficient output buffers. */
    static double matrices[3][32 * 141] = {{0}};
    double t[600];
    pcbphys_loads_transient task = {
        4096, 141, 600, 32 * 141, t, matrices[0], matrices[1], matrices[2],
        4e-12, 256e-12 / 2.5631031310892007, 256, 1, 50,
        50, 0, 1e6, 0.5, 2, 5, 0.25, 9.25, 0, 0.01, 1e-6, 1, 2
    };
    pcbphys_loads_sample points[3];
    pcbphys_loads_interval cells[2];
    pcbphys_loads_range result;
    size_t i;
    for (i = 0; i < 600; ++i) t[i] = 4.0 * i - 1024.0;
    CHECK(pcbphys_loads_caprange(&task, points, 2, cells, 2, &result, NULL, 0) ==
          PCBPHYS_LOADS_INVALID);
    CHECK(!pcbphys_loads_caprange(&task, points, 3, cells, 2, &result, NULL, 0));
    CHECK(result.intervals == 2 && result.peak_lower_v == 0);
    CHECK(points[0].pf == 0.5 && points[1].pf == 2 && points[2].pf == 5);
    CHECK(cells[0].hi_pf == cells[1].lo_pf && result.screened_ceiling_v < 1e-9);
    matrices[0][30] = 1.0; /* DC S[far2,far2] with a very high shunt R. */
    task.far_ohm = 1e10;
    CHECK(pcbphys_loads_caprange(&task, points, 3, cells, 2, &result, NULL, 0) ==
          PCBPHYS_LOADS_NUMERICAL);
    matrices[0][30] = 0;
    task.wrap_floor = 0.02;
    CHECK(pcbphys_loads_caprange(&task, points, 3, cells, 2, &result, NULL, 0) ==
          PCBPHYS_LOADS_TIME_SCREEN);
    task.wrap_floor = 0;
    task.resolution_v = 1e-14;
    CHECK(pcbphys_loads_caprange(&task, points, 3, cells, 2, &result, NULL, 0) ==
          PCBPHYS_LOADS_SUBDIVISION);
    task.stop_ps = 1e8;
    CHECK(pcbphys_loads_caprange(&task, points, 3, cells, 2, &result, NULL, 0) ==
          PCBPHYS_LOADS_INVALID);
    return 0;
}

int main(void) {
    return frequency() || transient();
}
