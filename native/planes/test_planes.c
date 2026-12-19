/* SPDX-License-Identifier: GPL-3.0-only */
#include "pcbphys_planes.h"
#include <math.h>
#include <stdio.h>

#define TEST(condition) do { if (!(condition)) { \
    fprintf(stderr, "test_planes line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

int main(void) {
    const double xy[] = {0,0, 100,0, 100,50, 0,50};
    uint32_t cells[] = {0,1,2, 0,2,3};
    int32_t port[] = {0,0};
    pcbphys_planes_mesh mesh = {4, 2, 1, 4, xy, 8, cells, 6, port, 2};
    pcbphys_planes_model *model = NULL;
    pcbphys_planes_info info;
    const double z[] = {0.002,0.03}, y[] = {0,100}, shunt[] = {0,0, 0,0};
    double result[8], lower[8], residual;
    TEST(pcbphys_planes_abi() == 1);
    TEST(pcbphys_planes_create(NULL, &info, &model) == PCBPHYS_PLANES_INVALID);
    mesh.index_count--;
    TEST(pcbphys_planes_create(&mesh, &info, &model) == PCBPHYS_PLANES_INVALID);
    mesh.index_count++;
    cells[2] = 4;
    TEST(pcbphys_planes_create(&mesh, &info, &model) == PCBPHYS_PLANES_INVALID);
    cells[2] = 2;
    TEST(!pcbphys_planes_create(&mesh, &info, &model) && model);
    TEST(info.modes == 0 && fabs(info.area_m2 - 0.005) < 1e-15);
    TEST(pcbphys_planes_solve(model, 1, z,y,2,shunt,2,result,1,NULL,0,&residual)
         == PCBPHYS_PLANES_INVALID);
    TEST(!pcbphys_planes_solve(model, 1, z,y,2,shunt,2,result,2,lower,2,&residual));
    /* An exact uniform port only sees the parallel-plate capacitance. */
    TEST(fabs(result[0]) < 1e-13 && fabs(result[1] + 2) < 1e-13);
    TEST(fabs(lower[1] + 2) < 1e-13 && residual < 1e-12);
    pcbphys_planes_destroy(model);
    mesh.ports = 2;
    port[1] = 1;
    TEST(!pcbphys_planes_create(&mesh, &info, &model) && info.modes > 0);
    TEST(!pcbphys_planes_solve(model, 1, z,y,2,shunt,4,result,8,NULL,0,&residual));
    TEST(result[0] > 0 && fabs(result[0] - result[6]) < 1e-12);
    TEST(fabs(result[2] - result[4]) < 1e-12 && fabs(result[3] - result[5]) < 1e-12);
    TEST(fabs(result[0]+result[2]) < 1e-12 && fabs(result[1]+result[3]+4) < 1e-12);
    pcbphys_planes_destroy(model);
    pcbphys_planes_destroy(NULL);

    {
        double f[] = {10,19,20,21,30}, r[] = {0,0,0,0,0}, amp[5][5];
        pcbphys_planes_curve curves[5];
        pcbphys_planes_change out;
        int i;
        for (i = 0; i < 5; ++i) {
            amp[i][0] = amp[i][4] = 1;
            amp[i][1] = amp[i][3] = 2;
            amp[i][2] = 10 * (0.9 + 0.05 * i);
            curves[i].count = 5;
            curves[i].hz = f;
            curves[i].mohm = amp[i];
            curves[i].radius_mohm = r;
        }
        TEST(pcbphys_planes_sensitivity(curves,4,0.1,&out) == PCBPHYS_PLANES_INVALID);
        TEST(!pcbphys_planes_sensitivity(curves,5,0.1,&out));
        TEST(fabs(out.magnitude.half_step - 1) < 1e-12 && out.magnitude.lower > 0);
        TEST(out.frequency.lower < 0 && out.frequency.upper > 0);
        amp[0][0] = 99;
        TEST(pcbphys_planes_sensitivity(curves,5,0.1,&out) == PCBPHYS_PLANES_UNRESOLVED_PEAK);
    }
    return 0;
}
