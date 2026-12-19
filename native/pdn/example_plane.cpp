// SPDX-License-Identifier: GPL-3.0-only
// Two reproducible, fixed-grid and adaptive examples. No file access or Python.
// Inputs mirror examples/pdn/{shared,cavity}.pdn. All markers are observations.
#include "adaptive.hpp"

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

const char* decision(Decision value) {
    if (value == Decision::pass) return "pass";
    if (value == Decision::fail) return "fail";
    return "inconclusive";
}

std::vector<Probe> monitors(bool bare) {
    if (bare) {
        return {{1, 0, Target({{1e8, 2200}, {6e8, 4000}, {1.1e9, 6000}})}};
    }
    return {{1, 1, Target::budget(40, 0.8)}, {2, 1, Target(25)}};
}

// Vary the declared component assumptions on an immutable plane. A fixed
// 13 MHz check and the independently refined band can give different answers.
int variants(const Case& c, const PlanePair& model) {
    const auto probes = monitors(false);
    std::cout << std::setprecision(17)
              << "c2_esl_nh,c2_nf,z13_mohm,point_limit,peak_hz,peak_mohm,band_verdict,points\n";
    for (double esl : {0.2, 0.48, 1.2}) {
        for (double nf : {60, 100, 140}) {
            auto loads = c.shunts;
            loads.at(2).inductance_nh = esl;
            loads.at(2).capacitance_nf = nf;
            const auto at13 = model.evaluate({13e6}, loads).at(0, c.observe, c.drive);
            const auto report = sweep(model, loads, probes, {c.start_hz});
            const auto& sense = report.probes.at(1);
            std::cout << esl << ',' << nf << ',' << std::abs(at13.ohm) * 1e3 << ','
                      << label(at13.compare_mohm(25)) << ',' << report.hz[sense.peak] << ','
                      << report.at(sense.peak, 1).magnitude_mohm << ',' << decision(sense.decision)
                      << ',' << report.hz.size() << '\n';
        }
    }
    return std::cout.good() ? 0 : 1;
}

int adaptive_example(bool bare, const Case& c, const PlanePair& model, bool csv) {
    const auto probes = monitors(bare);
    const auto report = sweep(model, c.shunts, probes, {c.start_hz, bare ? 48u : 64u});
    std::cout << std::setprecision(17);
    if (csv) {
        std::cout << "frequency_hz,observe,drive,real_mohm,imag_mohm,bound_mohm,target_mohm,point_limit\n";
        for (std::size_t i = 0; i < report.hz.size(); ++i) {
            for (std::size_t j = 0; j < probes.size(); ++j) {
                const auto& point = report.at(i, j);
                std::cout << report.hz[i] << ',' << probes[j].observe << ',' << probes[j].drive
                          << ',' << point.real_mohm << ',' << point.imag_mohm << ','
                          << point.spatial_bound_mohm << ',' << point.target_mohm << ','
                          << label(point.limit()) << '\n';
            }
        }
    } else {
        std::cout << std::setprecision(10) << "adaptive " << (bare ? "cavity" : "shared")
                  << " base=" << report.quality.base_points << " points=" << report.hz.size()
                  << " verdict=" << decision(report.decision) << " continuous_band_proof=false\n";
        for (std::size_t j = 0; j < probes.size(); ++j) {
            const auto& p = report.probes[j];
            std::cout << "observe=" << probes[j].observe << " drive=" << probes[j].drive
                      << " verdict=" << decision(p.decision)
                      << " peak_mohm=" << report.at(p.peak, j).magnitude_mohm
                      << " peak_hz=" << report.hz[p.peak]
                      << " max_ratio=" << report.at(p.worst, j).ratio()
                      << " worst_hz=" << report.hz[p.worst]
                      << " bands=" << p.bands.size() << " ambiguous=" << p.ambiguous;
            if (p.marker) {
                const auto& m = *p.marker;
                const auto& v = report.at(m.index, j);
                std::cout << " drive_mm=(" << m.injection.x_mm << ',' << m.injection.y_mm
                          << ") observation_mm=(" << m.location.x_mm << ',' << m.location.y_mm
                          << ") witness_hz=" << report.hz[m.index]
                          << " witness_mohm=" << v.magnitude_mohm
                          << " target_mohm=" << v.target_mohm;
            }
            std::cout << '\n';
            for (const auto& band : p.bands) {
                std::cout << "  first_sample_hz=" << report.hz[band.first]
                          << " last_sample_hz=" << report.hz[band.last]
                          << " confirmed=" << band.confirmed << '\n';
            }
        }
    }
    if (!std::cout.good()) return 1;
    return report.decision == Decision::inconclusive ? 3 : 0;
}

int example(bool bare, const std::string& mode) {
    const Case c = bare ? cavity() : shared();
    const PlanePair model(c.plane, c.ports, c.stop_hz);
    if (mode == "--variants") return variants(c, model);
    if (mode == "--adaptive" || mode == "--adaptive-csv")
        return adaptive_example(bare, c, model, mode == "--adaptive-csv");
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
        (!mode.empty() && mode != "--csv" && mode != "--matrix" &&
         mode != "--adaptive" && mode != "--adaptive-csv" &&
         !(mode == "--variants" && name == "shared"))) {
        std::cerr << "Usage: pdn_example [shared|cavity] [--csv|--matrix|--adaptive|--adaptive-csv]"
                     " or pdn_example shared --variants\n";
        return 2;
    }
    try {
        return example(name == "cavity", mode);
    } catch (const std::exception& e) {
        std::cerr << "Cannot evaluate this plane: " << e.what() << '\n';
        return 3;
    }
}
