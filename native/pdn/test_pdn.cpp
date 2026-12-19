// SPDX-License-Identifier: GPL-3.0-only
// A small C++ consumer. No Python, NumPy or external headers are required.
#include "pcbphys_pdn.h"
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>

int main() {
    if (pcbphys_pdn_abi() != 2) return 1;
    // One uniform area port. All non-constant mode overlaps vanish exactly.
    // Z = 1 / (area * Y + Yshunt), independent of sheet impedance.
    const double zero[] = {0, 0, 0, 0, 0};
    const double sheet_z[] = {0.01, 0.2, 0.02, 0.5};
    const double y[] = {0.0, 0.1, 0.025, 0.25};
    const double shunt[] = {2.5, -1.0, 0, 0};
    pcbphys_pdn_basis uniform = {
        1, 0, 5, 0.002, 1.0e4, 1.0e6, nullptr, nullptr, zero, zero, zero
    };
    double z[4], bound[2], residual = 0;
    if (pcbphys_pdn_block(&uniform, 2, sheet_z, y, shunt, z, bound, &residual)) return 2;
    if (residual > 1e-14) return 3;
    for (unsigned i = 0; i < 2; ++i) {
        const std::complex<double> area(y[2 * i], y[2 * i + 1]);
        const std::complex<double> load(shunt[2 * i], shunt[2 * i + 1]);
        const std::complex<double> measured(z[2 * i], z[2 * i + 1]);
        const auto ideal = 1.0 / (area * uniform.area + load);
        if (!(std::abs(measured / ideal - 1.0) < 1e-13) || bound[i] != 0) return 4;
    }
    if (pcbphys_pdn_terminate(0, 1, zero, shunt, y, z, &residual) != 1) return 5;
    if (pcbphys_pdn_terminate(1, 1, zero, zero, zero, z, &residual) != 2) return 6;
    const double bad[] = {0, std::numeric_limits<double>::quiet_NaN()};
    if (pcbphys_pdn_terminate(1, 1, bad, shunt, y, z, &residual) != 2) return 7;
    uniform.cutoff = 0.01;
    if (pcbphys_pdn_block(&uniform, 2, sheet_z, y, shunt, z, bound, &residual) != 3) return 8;
    std::puts("PCBPhys PDN C ABI 2: uniform case and invalid inputs OK");
    return 0;
}
