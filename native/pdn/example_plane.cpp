// SPDX-License-Identifier: GPL-3.0-only
// Two reproducible, fixed-grid examples. No file access, JSON parser or Python.
// Inputs mirror examples/pdn/{shared,cavity}.pdn. All markers are observations.
#include "plane_pair.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace pcbphys;
struct Case {
    Plane plane;
    std::vector<Port> ports;
    std::vector<Shunt> shunts;
    std::size_t observe, drive;
    double start_hz, stop_hz;
    unsigned count;
};

Case shared() {
    return {
        {10, 10, 64, 44, 0.15, 4.1, 0.016, 35, 35, 1.724e-8},
        {{16, 32, 3, 3}, {58, 25, 1.6, 1.6}, {52, 46, 1.6, 1.6},
         {21, 28, 2, 2}, {56, 29, 1.6, 1.6}},
        {{0, 8, 1.8, std::nullopt}, {3, 16, 1.1, 10000}, {4, 10, 0.48, 100}},
        2, 1, 1e4, 30e6, 3001
    };
}

Case cavity() {
    return {
        {10, 10, 100, 60, 0.2, 4.0, 0.006, 35, 35, 1.724e-8},
        {{25, 40, 2, 2}, {95, 40, 2, 2}}, {}, 1, 0, 100e6, 1.1e9, 4001
    };
}

// Piecewise log-log interpolation of the bare pair's three target knots.
double target_mohm(bool bare, double f) {
    if (!bare) return 25;
    const bool first = f <= 600e6;
    const double lo = first ? 100e6 : 600e6, hi = first ? 600e6 : 1.1e9;
    const double a = first ? 2200 : 4000, b = first ? 4000 : 6000;
    return a * std::pow(b / a, std::log(f / lo) / std::log(hi / lo));
}

const char* label(Limit value) {
    if (value == Limit::above) return "above";
    if (value == Limit::below) return "below";
    return "inconclusive";
}

int example(bool bare, const std::string& mode) {
    const Case c = bare ? cavity() : shared();
    const PlanePair model(c.plane, c.ports, c.stop_hz);
    std::vector<double> f(c.count);
    for (unsigned i = 0; i < c.count; ++i)
        f[i] = c.start_hz + (c.stop_hz - c.start_hz) * i / (c.count - 1);
    const auto r = model.evaluate(f, c.shunts);
    const auto n = c.ports.size();
    std::cout << std::setprecision(17);
    if (mode == "--csv")
        std::cout << "frequency_hz,real_ohm,imag_ohm,bound_ohm,target_mohm,point_limit\n";
    if (mode == "--matrix")
        std::cout << "frequency_hz,observe,drive,real_ohm,imag_ohm,bound_ohm\n";
    double peak = 0, ratio = 0;
    unsigned imax = 0, worst = 0, above = 0, unresolved = 0;
    for (unsigned k = 0; k < c.count; ++k) {
        const auto v = r.at(k, c.observe, c.drive);
        const double target = target_mohm(bare, f[k]);
        const double magnitude = std::abs(v.ohm) * 1000;
        const auto verdict = v.compare_mohm(target);
        if (verdict == Limit::above) ++above;
        if (verdict == Limit::inconclusive) ++unresolved;
        if (magnitude > peak) {
            peak = magnitude;
            imax = k;
        }
        if (magnitude / target > ratio) {
            ratio = magnitude / target;
            worst = k;
        }
        if (mode == "--csv")
            std::cout << f[k] << ',' << v.ohm.real() << ',' << v.ohm.imag() << ','
                      << v.spatial_bound_ohm << ',' << target << ',' << label(verdict) << '\n';
        if (mode == "--matrix") {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    const auto a = r.at(k, i, j);
                    std::cout << f[k] << ',' << i << ',' << j << ',' << a.ohm.real()
                              << ',' << a.ohm.imag() << ',' << a.spatial_bound_ohm << '\n';
                }
            }
        }
    }
    if (mode.empty()) {
        const auto& point = c.ports[c.observe];
        const auto& drive = c.ports[c.drive];
        std::cout << std::setprecision(10)
                  << (bare ? "cavity IN -> OUT" : "shared LOAD -> SENSE")
                  << " | " << n << " ports | " << f.size() << " linear samples\n"
                  << "peak_mohm=" << peak << " peak_hz=" << f[imax]
                  << " max_ratio=" << ratio << " worst_hz=" << f[worst] << '\n'
                  << "drive_mm=(" << drive.x_mm << ',' << drive.y_mm
                  << ") observation_mm=(" << point.x_mm << ',' << point.y_mm << ")\n"
                  << "confirmed_above=" << above << " unresolved=" << unresolved
                  << " residual=" << r.residual() << "\n";
    }
    return std::cout.good() ? 0 : 1;
}
} // namespace

int main(int argc, char** argv) {
    const std::string name = argc >= 2 ? argv[1] : "shared";
    const std::string mode = argc >= 3 ? argv[2] : "";
    if (argc > 3 || (name != "shared" && name != "cavity") ||
        (!mode.empty() && mode != "--csv" && mode != "--matrix")) {
        std::cerr << "Usage: pdn_example [shared|cavity] [--csv|--matrix]\n";
        return 2;
    }
    try {
        return example(name == "cavity", mode);
    } catch (const std::exception& e) {
        std::cerr << "Cannot evaluate this plane: " << e.what() << '\n';
        return 3;
    }
}
