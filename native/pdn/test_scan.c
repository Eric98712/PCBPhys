// SPDX-License-Identifier: GPL-3.0-only
// Exercise the public extension from C, including lifetime across multiple scans.
#include "pcbphys_scan.h"

#include <stdio.h>

#define CHECK(expr) do { \
    if (!(expr)) { fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; } \
} while (0)

int main(void) {
    struct pcbphys_scan_plane plane = {10, 10, 64, 44, 0.15, 4.1, 0.016, 35, 35, 1.724e-8};
    struct pcbphys_scan_port ports[] = {{16, 32, 3, 3}, {58, 25, 1.6, 1.6},
        {52, 46, 1.6, 1.6}, {21, 28, 2, 2}, {56, 29, 1.6, 1.6}};
    struct pcbphys_scan_shunt loads[] = {{0, 8, 1.8, 0}, {3, 16, 1.1, 10000}, {4, 10, 0.48, 100}};
    double knots[] = {1e4, 25, 30e6, 25};
    struct pcbphys_scan_probe limits[] = {{1, 1, 0, NULL, 40, 0.8}, {2, 1, 2, knots, 0, 0}};
    struct pcbphys_scan_model* model = NULL;
    struct pcbphys_scan_result first = {0}, second = {0};
    uint32_t i, k;
    double value;
    CHECK(pcbphys_pdn_abi() == 2 && pcbphys_pdn_scan_abi() == 1);
    CHECK(pcbphys_pdn_model_new(&plane, ports, 5, 30e6, 384, NULL) == 1);
    CHECK(pcbphys_pdn_model_new(&plane, NULL, 5, 30e6, 384, &model) == 1 && !model);
    plane.gap_mm = 2;
    CHECK(pcbphys_pdn_model_new(&plane, ports, 5, 30e6, 384, &model) == 10 && !model);
    plane.gap_mm = 0.15;
    CHECK(pcbphys_pdn_model_new(&plane, ports, 5, 30e6, 384, &model) == 0 && model);
    CHECK(pcbphys_pdn_model_new(&plane, ports, 5, 30e6, 384, &model) == 1 && model);
    CHECK(pcbphys_pdn_scan(NULL, loads, 3, limits, 2, 1e4, 64, 0.005, &first) == 1);
    CHECK(pcbphys_pdn_scan(model, NULL, 3, limits, 2, 1e4, 64, 0.005, &first) == 1);
    CHECK(pcbphys_pdn_scan(model, loads, 3, limits, 2, 1e4, 64, 0.005, NULL) == 1);
    limits[1].knots = NULL;
    CHECK(pcbphys_pdn_scan(model, loads, 3, limits, 2, 1e4, 64, 0.005, &first) == 1);
    CHECK(!first.storage);
    limits[1].knots = knots;
    CHECK(pcbphys_pdn_scan(model, loads, 3, limits, 2, 1e4, 64, 0.005, &first) == 0);
    CHECK(first.storage && first.probes == 2 && first.points > first.base_points);
    CHECK(first.hz[0] == 1e4 && first.hz[first.points - 1] == 30e6);
    for (i = 1; i < first.points; ++i) CHECK(first.hz[i] > first.hz[i-1]);
    CHECK(first.summaries[1].decision == 1 && first.summaries[1].witness >= 0);
    k = (uint32_t)first.summaries[1].witness;
    CHECK(k < first.points && first.hz[k] > 13.08e6 && first.hz[k] < 13.09e6);
    CHECK(first.samples[3] == 50 && first.samples[7] == 25);
    value = first.samples[4 * (k * 2 + 1)];
    CHECK(value > 200 && value < 282);
    CHECK(pcbphys_pdn_scan(model, loads, 3, limits, 2, 1e4, 64, 0.005, &first) == 1);
    knots[1] = knots[3] = 1000;
    loads[2].c_nf = 120;
    CHECK(pcbphys_pdn_scan(model, loads, 3, limits, 2, 1e4, 64, 0.005, &second) == 0);
    CHECK(second.storage && second.storage != first.storage);
    CHECK(second.summaries[1].decision == 0 && second.summaries[1].witness == -1);
    pcbphys_pdn_model_free(model);
    pcbphys_pdn_model_free(NULL);
    pcbphys_pdn_scan_free(&second);
    CHECK(!second.storage && !second.hz && !second.samples && !second.summaries && !second.points);
    CHECK(first.samples[7] == 25 && first.samples[4 * (k * 2 + 1)] == value);
    pcbphys_pdn_scan_free(&first);
    pcbphys_pdn_scan_free(&first);
    pcbphys_pdn_scan_free(NULL);
    return 0;
}
