// SPDX-License-Identifier: GPL-3.0-only
// Prepared, lossless line, 50 ohms, 200 mm/ns. No Python or board I/O.
#include "pcbphys.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace pcbphys;
    si::Medium medium{};
    medium.reference_ohm = 50;
    medium.modes = 1;
    const si::Line part{25, .4, .035, {250e-9}, {100e-12}, {80e-12}};
    si::Channel route(2, part);
    core::SignalSession session;
    const std::vector<double> hz{0, 1e9, 2e9};
    const auto at_1ghz = core::update(session, medium, route, hz)[1][0].through;
    const auto grid = core::time_grid(100, 250);
    const auto wave = core::step(medium, route, grid);
    const auto high = core::peaks(wave.values.data(), wave.channels, grid.samples, 1.0);
    const auto per_m = si::rlgc(medium, part, hz);
    route[1].length_mm += 1;
    const auto edited = core::update(session, medium, route, hz)[1][0].through;
    std::cout << "S21 at 1 GHz: " << at_1ghz << "\nL (nH/m): "
              << per_m[0][1][0] * 1e9 << "\nPeak (V): " << high.max_through_v
              << "\nEdited S21: " << edited << "\nReused: " << session.stats.reused << '\n';
    return std::abs(at_1ghz - si::Complex(0, -1)) < 1e-12 &&
           session.stats.reused == 1 && std::abs(high.max_through_v - 1) < 1e-6 ? 0 : 1;
}
