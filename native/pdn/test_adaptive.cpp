// SPDX-License-Identifier: GPL-3.0-only
#include "adaptive.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

using namespace pcbphys;

namespace {
void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

template<class F> void invalid(F f) {
    try { f(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Expected invalid input");
}

void narrow() {
    // A full-plane port has no non-uniform modes. Its antiresonance can be
    // narrower than one in a hundred million of the centre frequency.
    const Plane p{10, 10, 64, 44, 0.15, 4.1, 0, 35, 35, 1.724e-8};
    const PlanePair model(p, {{42, 32, 64, 44}}, 30e6);
    const double cap = 8.8541878188e-12 * 4.1 * 0.064 * 0.044 / 0.00015;
    const double freq = 1 / (2 * 3.14159265358979323846 * std::sqrt(1e-6 * cap));
    for (const auto ppd : {16u, 17u, 21u, 64u}) {
        const auto s = sweep(model, {{0, 0.0001, 1000, std::nullopt}},
                             {{0, 0, Target(1e9)}}, {1e6, ppd});
        const auto& q = s.probes.front();
        check(s.decision == Decision::fail && q.stable && q.marker, "Missed narrow LC peak");
        check(std::abs(s.hz[q.peak] / freq - 1) < 2e-10, "Incorrect narrow peak location");
        check(std::abs(s.at(q.peak, 0).magnitude_mohm * cap / 1e4 - 1) < 2e-5, "Narrow peak height");
        check(s.quality.adjacent_drop < 0.005, "Unresolved shoulders");
        std::cout << "narrow " << ppd << " points/decade => " << s.hz[q.peak] << " Hz\n";
    }
}

void loaded() {
    const Plane p{10, 10, 64, 44, 0.15, 4.1, 0.016, 35, 35, 1.724e-8};
    const std::vector<Port> ports{{16, 32, 3, 3}, {58, 25, 1.6, 1.6}, {52, 46, 1.6, 1.6},
                                  {21, 28, 2, 2}, {56, 29, 1.6, 1.6}};
    const std::vector<Shunt> shunts{{0, 8, 1.8, std::nullopt}, {3, 16, 1.1, 10000}, {4, 10, 0.48, 100}};
    const std::vector<Probe> probes{{1, 1, Target::budget(40, 0.8)}, {2, 1, Target(25)}};
    const PlanePair model(p, ports, 30e6);
    const auto s = sweep(model, shunts, probes, {1e4});
    check(s.decision == Decision::fail && s.probes.size() == 2, "Shared power verdict");
    check(s.hz.front() == 1e4 && s.hz.back() == 30e6, "Lost frequency endpoints");
    check(s.quality.max_residual < 1e-11 && s.quality.reciprocity_error_ohm < 1e-10, "Numerical checks");
    check(s.hz.size() > s.quality.base_points && s.quality.iterations >= 3, "Refinement count");
    for (std::size_t i = 1; i < s.hz.size(); ++i) check(s.hz[i] > s.hz[i-1], "Repeated frequency");
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& q = s.probes[i];
        check(q.marker && q.stable && q.bands.size() == 2, "Shared power marker");
        check(q.marker->location.x_mm == ports[i+1].x_mm && q.marker->injection.x_mm == 58,
              "Drive confused with observation");
        check(s.at(q.marker->index, i).limit() == Limit::above, "Marker must be confirmed");
        const auto peak = s.at(q.peak, i).magnitude_mohm;
        check(std::abs(peak - (i == 0 ? 301.1823 : 281.0894)) < 0.001, "Transfer magnitude");
        std::cout << "shared " << s.hz.size() << " samples: " << s.hz[q.peak] << " Hz at " << peak << " mOhm\n";
    }
    const PlanePair low(p, ports, 3e6);
    const Target curve({{1e4, 15}, {1e6, 18}, {3e6, 30}});
    const auto a = sweep(low, shunts, {probes[0], {2, 1, curve}}, {1e4});
    check(a.decision == Decision::pass && !a.probes[1].marker, "Budget verdict");
    check(std::abs(curve.at(1e5) - std::sqrt(15.0 * 18)) < 1e-12, "Log-log interpolation");
    const double start = 1.4e6, end = start * (1 + 1.001e-9);
    const Target sharp({{start, 160}, {end, 1.6}});
    check(sharp.at(start) == 160 && sharp.at(end) == 1.6, "Target knots must be exact");
    invalid([&] { sharp.at(2e6); });
    const Target exact(a.at(a.probes[0].peak, 0).magnitude_mohm);
    const auto b = sweep(low, shunts, {{1, 1, exact}}, {1e4});
    check(b.decision == Decision::inconclusive && !b.probes[0].marker && b.probes[0].ambiguous,
          "Uncertainty at the decision boundary");
    invalid([&] { sweep(model, shunts, {{0, 0, curve}}, {1e4}); });
    invalid([&] { sweep(model, shunts, {{99, 0, Target(25)}}, {1e4}); });
    invalid([&] { sweep(model, shunts, probes, {30e6}); });
    invalid([&] { sweep(model, {}, {}, {1e4}); });
    invalid([&] { Target::budget(1, 0); });
    invalid([&] { Target bad({{1e6, 25}, {1e6, 40}}); });
    invalid([&] { Target bad(std::numeric_limits<double>::quiet_NaN()); });
    try {
        sweep(model, shunts, probes, {1e4, 64, 0.005, 250});
        throw std::runtime_error("A partial sweep must not become a decision");
    } catch (const ModelError& e) {
        check(e.reason == Exclusion::frequency_budget, "Wrong frequency budget exclusion");
    }
}

void bare() {
    const Plane p{10, 10, 100, 60, 0.2, 4, 0.006, 35, 35, 1.724e-8};
    const PlanePair model(p, {{25,40,2,2},{95,40,2,2}}, 1.1e9);
    const Target rising({{1e8, 0.1}, {6e8, 4000}, {1.1e9, 6000}});
    const auto s = sweep(model, {}, {{1, 0, rising}}, {1e8, 16});
    const auto& q = s.probes[0];
    check(s.hz[q.worst] == 1e8 && std::abs(s.hz[q.peak] - 744.913e6) < 1e5, "Magnitude peak vs limit ratio");
    check(std::binary_search(s.hz.begin(), s.hz.end(), 6e8), "Missing target knot");
    check(q.marker && q.marker->index == q.worst, "Worst confirmed witness");
    check(s.quality.ratio_increase >= 0, "Ratio must not decrease under refinement");
}
} // namespace

int main() {
    try {
        narrow();
        loaded();
        bare();
        std::cout << "C++ adaptive sweep checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
