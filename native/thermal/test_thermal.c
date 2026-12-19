/* SPDX-License-Identifier: GPL-3.0-only */
#include "pcbphys_thermal.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do { if (!(x)) { fprintf(stderr, "thermal check %d: %s\n", __LINE__, #x); \
    return 1; } } while (0)

int main(void) {
    pcbphys_thermal_model *model = NULL;
    int64_t a[] = {0}, b[] = {1};
    double g[] = {2}, sink[] = {0, 1};
    double watts[] = {1, 0, 0, 1}, rise[4] = {0};
    CHECK(pcbphys_thermal_abi() == 1);
    CHECK(pcbphys_thermal_create(2, 1, a, b, g, sink, NULL) == 1);
    CHECK(pcbphys_thermal_create(2, 0, NULL, NULL, NULL, sink, &model) == 4 && !model);
    CHECK(pcbphys_thermal_create(131073, 1, a, b, g, sink, &model) == 3 && !model);
    g[0] = NAN;
    CHECK(pcbphys_thermal_create(2, 1, a, b, g, sink, &model) == 1 && !model);
    g[0] = 2;
    CHECK(pcbphys_thermal_create(2, 1, a, b, g, sink, &model) == 0 && model);
    CHECK(pcbphys_thermal_create(2, 1, a, b, g, sink, &model) == 1 && model);
    CHECK(pcbphys_thermal_solve(NULL, 2, watts, 4, rise, 4) == 1);
    CHECK(pcbphys_thermal_solve(model, 2, watts, 3, rise, 4) == 1);
    CHECK(pcbphys_thermal_solve(model, 2, watts, 4, rise, 3) == 1);
    CHECK(pcbphys_thermal_solve(model, 2, watts, 4, watts, 4) == 1);
    CHECK(pcbphys_thermal_solve(model, 65, watts, 4, rise, 4) == 3);
    sink[1] = 0;
    g[0] = 9;
    CHECK(pcbphys_thermal_solve(model, 2, watts, 4, rise, 4) == 0);
    CHECK(fabs(rise[0] - 1.5) < 1e-12 && fabs(rise[1] - 1) < 1e-12);
    CHECK(fabs(rise[2] - 1) < 1e-12 && fabs(rise[3] - 1) < 1e-12);
    watts[0] = 3;
    CHECK(pcbphys_thermal_solve(model, 1, watts, 2, rise, 2) == 0);
    CHECK(fabs(rise[0] - 4.5) < 1e-12 && fabs(rise[1] - 3) < 1e-12);
    watts[0] = NAN;
    CHECK(pcbphys_thermal_solve(model, 1, watts, 2, rise, 2) == 1);
    pcbphys_thermal_destroy(model);
    pcbphys_thermal_destroy(NULL);
    {
        double xy[] = {0, 0, 1, 0, 0, 1}, edges[] = {0, 0.5, 1};
        double area[4] = {0};
        int64_t triangle[4], cell[4];
        size_t used = 0;
        CHECK(pcbphys_thermal_project(1, xy, 2, 2, edges, edges, 4,
              triangle, cell, area, &used) == 0 && used == 3);
        CHECK(cell[0] == 0 && cell[1] == 1 && cell[2] == 2 && triangle[2] == 0);
        CHECK(area[0] == 0.25 && area[1] == 0.125 && area[2] == 0.125);
        CHECK(pcbphys_thermal_project(1, xy, 2, 2, edges, edges, 2,
              triangle, cell, area, &used) == 1 && used == 0);
        xy[0] = -1;
        CHECK(pcbphys_thermal_project(1, xy, 2, 2, edges, edges, 4,
              triangle, cell, area, &used) == 1);
    }
    return 0;
}
