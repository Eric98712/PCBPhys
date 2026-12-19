// SPDX-License-Identifier: GPL-3.0-only
#include "plane_pair.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace pcbphys;

namespace {
template<class Expected, class F> bool throws(F check) {
    try {
        check();
    } catch (const Expected&) {
        return true;
    }
    return false;
}
} // namespace

int main() {
    const Plane p{10, 20, 60, 40, 0.15, 4.1, 0.016, 17.5, 35, 1.724e-8};
    const Port full{40, 40, 60, 40};
    const PlanePair one(p, {full}, 2e8);
    // The uniform port has only the zero mode. Compare the RLC + RL + plane
    // admittances directly, including the dielectric loss and both branches.
    const double w = 2 * 3.14159265358979323846 * 20e6;
    const std::complex<double> jw(0, w);
    const auto y = w * std::complex<double>(0.016, 1) * (8.8541878188e-12 * 4.1 / 0.00015) * 0.0024;
    const auto y1 = 1.0 / (0.015 + jw * 0.8e-9);
    const auto y2 = 1.0 / (0.009 + jw * 0.3e-9 + 1.0 / (jw * 100e-9));
    const auto response = one.evaluate({20e6}, {{0, 15, 0.8, std::nullopt}, {0, 9, 0.3, 100}});
    const auto a = response.at(0, 0, 0);
    if (!(std::abs(a.ohm * (y + y1 + y2) - 1.0) < 1e-12)) return 1;
    const double t = std::abs(a.ohm) * 1e3;
    if (a.compare_mohm(t) != Limit::inconclusive || a.compare_mohm(2*t) != Limit::below ||
        a.compare_mohm(t/2) != Limit::above) return 2;
    if (!throws<std::out_of_range>([&] { response.at(1, 0, 0); }) ||
        !throws<std::out_of_range>([&] { response.at(0, 0, 1); })) return 3;
    if (!throws<std::invalid_argument>([&] { PlanePair duplicate(p, {full, full}, 1e6); }) ||
        !throws<std::invalid_argument>([&] { PlanePair outside(p, {{0, 0, 1, 1}}, 1e6); }) ||
        !throws<std::invalid_argument>([&] { PlanePair empty(p, {}, 1e6); })) return 4;
    if (!throws<std::invalid_argument>([&] { one.evaluate({2.1e8}); }) ||
        !throws<std::invalid_argument>([&] { one.evaluate({std::numeric_limits<double>::quiet_NaN()}); }) ||
        !throws<std::invalid_argument>([&] { one.evaluate(std::vector<double>(4097, 1e6)); }) ||
        !throws<std::invalid_argument>([&] { one.evaluate({1e6}, {{1, 1, 1, 1}}); }) ||
        !throws<std::invalid_argument>([&] { one.evaluate({1e6}, {{0, 1, 1, 0}}); })) return 5;
    // A symmetric, unloaded line of 16 ports exercises both the maximum port
    // count and the symmetry of finite-area overlaps. Frequencies can repeat.
    std::vector<Port> ports;
    for (unsigned i = 0; i < 16; ++i) ports.push_back({17.5 + i * 3, 40, 1.0, 1.5});
    const PlanePair many(p, ports, 1e8, 128);
    const auto copy = many;
    const auto r = copy.evaluate({1e8, 1e5, 1e8});
    for (unsigned i = 0; i < 16; ++i) {
        for (unsigned j = 0; j < 16; ++j) {
            if (r.at(0, i, j).ohm != r.at(2, i, j).ohm) return 6;
            if (!(std::abs(r.at(0, i, j).ohm - r.at(0, 15-i, 15-j).ohm) < 1e-10)) return 7;
        }
    }
    std::cout << "C++ plane API: RLC, limits, invalid inputs, copies and 16-port symmetry OK\n";
    return 0;
}
