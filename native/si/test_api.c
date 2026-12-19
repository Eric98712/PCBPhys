/* SPDX-License-Identifier: GPL-3.0-only */
#include "pcbphys_si.h"
#include <math.h>
#include <stdio.h>

#define CHECK(x) do { if (!(x)) { fprintf(stderr, "Check failed at %d: %s\n", __LINE__, #x); return 1; } } while (0)

int main(void) {
    pcbphys_si_medium m = {50, 0, 0, 0, 0, 0, 0, 1, 0};
    pcbphys_si_line a[3] = {{50, 0.4, 0.035, {2.5e-7,0}, {1e-10,0}, {8e-11,0}}};
    pcbphys_si_drive d = {5e9, 100, 1, 64};
    pcbphys_si_plan p;
    pcbphys_si_section section;
    pcbphys_si_result r;
    const double f[] = {0, 1e9};
    double s[18] = {0};
    double period[127*64+2] = {0};
    a[1] = a[2] = a[0];
    CHECK(pcbphys_si_abi() == 1);
    CHECK(pcbphys_si_make_plan(NULL, &p) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_make_plan(&d, &p) == 0 && p.samples_per_ui == 64);
    s[0] = 17;
    s[17] = 19;
    CHECK(pcbphys_si_network(&m, a, 1, f, 2, s + 1, 15) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_network(&m, a, 129, f, 2, s + 1, 16) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_network(&m, a, 1, f, 2, NULL, 16) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_network(&m, a, 1, f, 2, s + 1, 16) == 0);
    CHECK(s[0] == 17 && s[17] == 19 && s[3] == 1 && s[5] == 1);
    CHECK(fabs(s[12] + 1) < 1e-13 && fabs(s[14] + 1) < 1e-13);
    period[0] = 13;
    period[127*64 + 1] = 23;
    CHECK(pcbphys_si_eye(&m, a, 3, &d, &r, &section, 1, period+1, 127*64 - 1) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_eye(&m, a, 2, &d, &r, &section, 1, period+1, 127*64) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_eye(&m, a, 3, &d, NULL, &section, 1, period+1, 127*64) == PCBPHYS_SI_INVALID);
    CHECK(pcbphys_si_eye(&m, a, 3, &d, &r, &section, 1, period+1, 127*64) == 0);
    CHECK(period[0] == 13 && period[127*64 + 1] == 23);
    CHECK(r.missed_bits == 0 && fabs(r.period_mean_v - 1.0/254) < 1e-13);
    CHECK(fabs(section.nominal_ohm - 50) < 1e-13 && fabs(section.flight_ps - 250) < 1e-12);
    a[1].width_mm *= 2;
    CHECK(pcbphys_si_eye(&m, a, 3, &d, &r, &section, 1, period+1, 127*64) == PCBPHYS_SI_INVALID);
    a[0].l_h_m[0] = NAN;
    CHECK(pcbphys_si_network(&m, a, 1, f, 2, s+1, 16) == PCBPHYS_SI_INVALID);
    d.rise_ps = 2.5;
    d.bitrate_bps = 1;
    CHECK(pcbphys_si_make_plan(&d, &p) == PCBPHYS_SI_SAMPLING);
    d.rise_ps = 1e7;
    d.bitrate_bps = 1e12;
    CHECK(pcbphys_si_make_plan(&d, &p) == PCBPHYS_SI_BANDWIDTH);
    return 0;
}
