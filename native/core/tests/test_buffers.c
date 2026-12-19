/* SPDX-License-Identifier: GPL-3.0-only */
#include "pcbphys_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(test) do { if (!(test)) { \
    fprintf(stderr, "Core check failed at %d: %s\n", __LINE__, #test); return 1; \
} } while (0)

int main(void) {
    pcbphys_si_medium medium = {0};
    const pcbphys_si_line line = {50, .4, .035, {250e-9}, {100e-12}, {80e-12}};
    const double f[] = {0, 1e9, 2e9}, rho[] = {0, 1, -1, 0.5};
    double buf[96] = {0}, *waves;
    pcbphys_time_grid g = {0};
    pcbphys_step_checks q = {0};
    pcbphys_peaks peaks;
    pcbphys_reuse reuse;
    pcbphys_window_result result;
    pcbphys_signal_session *s = pcbphys_signal_create();
    pcbphys_coupling_session *pair = pcbphys_coupling_create();
    const double l[] = {250e-9, 0, 0, 250e-9}, c[] = {100e-12, 0, 0, 100e-12};
    pcbphys_pair_modes modes;
    const char data[] = "(kicad_pcb (version 1)(net 1 \"()\\\"\\\"\"))";
    size_t offsets[4], count;
    medium.reference_ohm = 50;
    medium.modes = 1;
    CHECK(pcbphys_core_abi()==1 && pcbphys_pdn_abi()==2 && pcbphys_pdn_scan_abi()==1);
    CHECK(pcbphys_si_abi()==1 && pcbphys_field_abi()==1 && pcbphys_loads_abi()==1);
    CHECK(s && pair);
    CHECK(pcbphys_signal_grid(100, 250, 0, &g)==0 && g.samples>256);
    CHECK(pcbphys_signal_grid(100, 250, 0, NULL)!=0);
    CHECK(pcbphys_signal_grid(100, 250, 5, &g)!=0);
    CHECK(pcbphys_signal_grid(100, 250, 0, &g)==0);
    buf[18] = 1234;
    CHECK(pcbphys_signal_modal(s,&medium,&line,1,f,3,buf,17)!=0);
    CHECK(pcbphys_signal_modal(s,&medium,&line,1,f,3,buf,18)==0);
    CHECK(fabs(buf[9]+1)<1e-12 && buf[18]==1234);
    CHECK(pcbphys_signal_modal(s,&medium,&line,1,f,3,buf,18)==0);
    CHECK(pcbphys_signal_stats(s,&reuse)==0 && reuse.reused==1);
    CHECK(pcbphys_signal_rlgc(&medium,&line,f,3,buf,11)!=0);
    CHECK(pcbphys_signal_rlgc(&medium,&line,f,3,buf,12)==0);
    CHECK(fabs(buf[1]-250e-9)<1e-18 && fabs(buf[3]-100e-12)<1e-21);
    CHECK(pcbphys_signal_tdr(rho,4,50,buf)==0);
    CHECK(buf[0]==50 && isnan(buf[1]) && isnan(buf[2]) && buf[3]==150);
    CHECK(pcbphys_signal_window(f,rho,rho,rho,3,0,0,2e9,1,&result)==0 && result.worst_at_ps==1e9);
    CHECK(pcbphys_signal_window(f,rho,rho,rho,3,0,-1,2e9,1,&result)!=0);
    waves = (double*)calloc(2*g.samples+1, sizeof(double));
    CHECK(waves);
    CHECK(pcbphys_signal_step(s,&medium,&line,1,&g,NULL,waves,2*g.samples-1,&q)!=0);
    CHECK(pcbphys_signal_step(s,&medium,&line,1,&g,NULL,waves,2*g.samples,&q)==0);
    CHECK(fabs(waves[g.samples+416]-.5)<1e-7 && waves[2*g.samples]==0 && q.wrap_change_abs<1e-6);
    CHECK(pcbphys_signal_peaks(waves,2,g.samples,1,&peaks)==0 && peaks.max_reflected_fraction<1e-12);
    CHECK(pcbphys_signal_peaks(waves,3,g.samples,1,&peaks)!=0);
    free(waves);
    pcbphys_signal_destroy(s);
    pcbphys_signal_destroy(NULL);

    CHECK(pcbphys_coupling_modes(l,c,50,50,50,4,1,0,&modes)==0);
    CHECK(pcbphys_coupling_scatter(pair,&modes,1,f,3,buf,95)!=0);
    CHECK(pcbphys_coupling_scatter(pair,&modes,1,f,3,buf,96)==0);
    CHECK(fabs(buf[49]+1)<1e-12 && fabs(buf[57])<1e-12);
    CHECK(pcbphys_coupling_modes(l,c,50,55,50,4,1,0,&modes)!=0);
    pcbphys_coupling_destroy(pair);
    pcbphys_coupling_destroy(NULL);
    CHECK(pcbphys_kicad_records(data,strlen(data),NULL,0,&count)==0 && count==2);
    CHECK(pcbphys_kicad_records(data,strlen(data),offsets,1,&count)!=0);
    CHECK(pcbphys_kicad_records(data,strlen(data),offsets,2,&count)==0);
    CHECK(offsets[1]==offsets[2] && offsets[3]==strlen(data)-1);
    CHECK(pcbphys_kicad_records(data,strlen(data)-1,NULL,0,&count)!=0);
    return 0;
}
