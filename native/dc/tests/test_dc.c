/* SPDX-License-Identifier: GPL-3.0-only
 * Direct C consumer. One right triangle has two unit conductances and
 * an exactly zero coefficient across the hypotenuse.
 */
#include "../pcbphys_dc.h"
#include <math.h>
#include <stdio.h>

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "DC check failed on line %d\n", __LINE__); return 1; \
} } while (0)
#define NEAR(x,y) (fabs((x)-(y)) < 1e-12)

int main(void) {
    int64_t ids[] = {0,1,2};
    const double grad[] = {-1,-1,1,0,0,1};
    const double xy[] = {0,0,1,0,0,1};
    const double area = 0.5, sheet = 2.0, rho = 0.001, one = 1;
    const int32_t layer = 0;
    const pcbphys_dc_mesh m = {3,1,1,ids,ids,grad,&area,&sheet,&rho};
    const pcbphys_dc_tap tap0 = {1,ids,&one};
    const pcbphys_dc_tap tap1 = {1,ids+1,&one};
    const pcbphys_dc_tap tap2 = {1,ids+2,&one};
    pcbphys_dc_pair drive = {tap1,tap0,-1,0};
    pcbphys_dc_pair observe = {tap2,tap0,-1,0};
    pcbphys_dc_input job = {3,1,1,1,0,0,&m,&layer,&drive,&observe,NULL,NULL};
    pcbphys_dc_output out = {0};
    double x[4] = {0,0,0,1234};
    double z, h, kelvin, layer_loss;
    int32_t component[3];
    out.voltage.data = x;
    out.voltage.count = 3;
    out.z.data = &z;
    out.h.data = &h;
    out.kelvin.data = &kelvin;
    out.layer_loss.data = &layer_loss;
    out.z.count = out.h.count = out.kelvin.count = out.layer_loss.count = 1;
    out.component = component;
    out.component_count = 3;
    CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_OK);
    CHECK(out.passed && out.unknowns == 2 && out.matrix_nnz == 7);
    CHECK(NEAR(z,1) && NEAR(h,0) && NEAR(layer_loss,1));
    CHECK(NEAR(x[0],0) && NEAR(x[1],1) && NEAR(x[2],0) && x[3] == 1234);

    {
        const double drive_a = -2;
        double volts[3], current[2], power, gram, jump;
        const double boundary[] = {0,2};
        pcbphys_dc_buffer v = {volts,3}, j = {current,2}, q = {&power,1};
        pcbphys_dc_buffer g = {&gram,1}, residual = {&jump,1};
        pcbphys_dc_edge worst;
        CHECK(pcbphys_dc_fields(&m,3,1,x,&drive_a,v,j,q) == PCBPHYS_DC_OK);
        CHECK(NEAR(volts[1],-2) && NEAR(current[0],2) && NEAR(current[1],0));
        CHECK(NEAR(power,4));
        CHECK(pcbphys_dc_upper(&m,3,1,2,ids,boundary,g) == PCBPHYS_DC_OK);
        CHECK(NEAR(gram,1));
        CHECK(pcbphys_dc_flux(&m,3,1,xy,x,&z,residual,&worst) == PCBPHYS_DC_OK);
        CHECK(NEAR(jump,0) && worst.face == -1);
        j.count = 1;
        CHECK(pcbphys_dc_fields(&m,3,1,x,&drive_a,v,j,q) == PCBPHYS_DC_INVALID);
    }

    {
        size_t used;
        int64_t children[12];
        double coords[12];
        pcbphys_dc_buffer points = {coords,12};
        CHECK(pcbphys_dc_refine(3,1,6,xy,ids,points,children,12,&used) == PCBPHYS_DC_OK);
        CHECK(used == 6 && children[9] == 3 && children[10] == 5 && children[11] == 4);
        CHECK(NEAR(coords[10],0.5) && NEAR(coords[11],0.5));
        CHECK(pcbphys_dc_refine(3,1,5,xy,ids,points,children,12,&used) == PCBPHYS_DC_LIMIT);
        CHECK(pcbphys_dc_refine(3,1,6,xy,ids,points,children,11,&used) == PCBPHYS_DC_INVALID);
    }

    /* Add a 1 ohm branch between 1 and 2. The new path through vertex 2
     * is 2 ohms, parallel to the original 1 ohm path. */
    {
        pcbphys_dc_link r = {0};
        double branch;
        r.a = 1;
        r.b = 2;
        r.ohm = 1;
        job.links = 1;
        job.link = &r;
        observe.kelvin_link = 0;
        observe.reference_ohm = 0.5;
        out.branch.data = &branch;
        out.branch.count = 1;
        CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_OK);
        CHECK(out.passed && NEAR(z,2.0/3) && NEAR(h,1.0/3));
        CHECK(NEAR(branch,1.0/3) && NEAR(kelvin,1.0/6));
        CHECK(NEAR(layer_loss,5.0/9));
        r.ohm = -1;
        CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_INVALID);
        job.links = 0;
        job.link = NULL;
        observe.kelvin_link = -1;
    }

    CHECK(pcbphys_dc_solve(NULL,&out) == PCBPHYS_DC_INVALID);
    CHECK(pcbphys_dc_solve(&job,NULL) == PCBPHYS_DC_INVALID);
    out.voltage.count = 2;
    CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_INVALID && x[3] == 1234);
    out.voltage.count = 3;
    ids[2] = 3;
    CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_INVALID);
    ids[2] = 2;
    drive.negative = tap1;
    CHECK(pcbphys_dc_solve(&job,&out) == PCBPHYS_DC_SHORT_PORT);
    return 0;
}
