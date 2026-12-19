/* SPDX-License-Identifier: GPL-3.0-only */
#include "../pcbphys_core.h"
#include <math.h>
#include <stdio.h>
#define CHECK(t) do { if (!(t)) { fprintf(stderr, "line %d\n", __LINE__); return 1; } } while (0)
int main(void) {
    double r[4]={0}, l[4]={1,.25,.25,1}, dt=2, a[8]={0,0,3,-2,0,0,0,0};
    double v[8], x[8];
    CHECK(pcbphys_transients_abi()==1);
    CHECK(pcbphys_transients_bounce(2,1,r,l,4,&dt,1,a,8,v,8,x,8)==0);
    CHECK(x[0]==0 && x[2]==750 && x[3]==.5 && x[6]==187.5);
    CHECK(pcbphys_transients_bounce(2,1,r,l,4,&dt,1,a,8,v,7,x,8)==1);
    l[1]=l[2]=1.01;
    CHECK(pcbphys_transients_bounce(2,1,r,l,4,&dt,1,a,8,v,8,x,8)==1);
    l[1]=l[2]=1;
    CHECK(pcbphys_transients_bounce(2,1,r,l,4,&dt,1,a,8,v,8,x,8)==0);
    CHECK(x[6]==750);
    {
        const double t[]={0.,.5,1.}, tri[]={0.,1.,0.,0.,1.,-1.,0.,0.};
        const uint32_t order[]={1,2,3};
        double tones[6];
        CHECK(pcbphys_transients_spectrum(2,t,3,tri,8,order,3,tones,6)==0);
        CHECK(fabs(tones[0]+.2865795841253782)<1e-14 && fabs(tones[1])<1e-14);
        CHECK(fabs(tones[2])<1e-14 && fabs(tones[4]-tones[0]/9)<1e-14);
        CHECK(pcbphys_transients_spectrum(2,t,2,tri,8,order,3,tones,6)==1);
    }
    {
        const double f[]={0.,1e6};
        double z[4];
        CHECK(pcbphys_transients_impedance(1,.01,1e-9,0,f,2,z,4)==0);
        CHECK(z[0]==.01 && z[1]==0 && z[2]==.01 && fabs(z[3]-.00628318530718)<1e-14);
        CHECK(pcbphys_transients_impedance(2,.01,1e-9,1e-6,f,2,z,4)==1);
        CHECK(pcbphys_transients_impedance(3,50,0,1e-12,f,2,z,4)==0);
        CHECK(z[0]==50 && z[3]<0 && z[2]<50);
    }
    {
        double line[6]={-5,0,0,5,0,0}, obs[3]={0,0,30000}, freq=1e8, e[6];
        CHECK(pcbphys_transients_radiation(2,line,6,obs,3,&freq,1,e,6)==0);
        CHECK(fabs(hypot(e[0],e[1])-376.730313668*1e8*.01/(2*299792458.*30))<1e-13);
        CHECK(e[2]==0 && e[3]==0 && e[4]==0 && e[5]==0);
        CHECK(pcbphys_transients_radiation(2,line,6,obs,3,&freq,1,e,5)==1);
        freq=0;
        CHECK(pcbphys_transients_radiation(2,line,6,obs,3,&freq,1,e,6)==1);
    }
    return 0;
}
