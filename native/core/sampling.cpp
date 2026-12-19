// SPDX-License-Identifier: GPL-3.0-only
#include "sampling.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pcbphys::core {
WindowResult sample(const double* t, const double* wave, const double* mesh,
                    const double* extent, std::size_t count, double period_v,
                    double start_ps, double stop_ps, double scale) {
    if (!t || !wave || !mesh || !extent || !count ||
        !(period_v >= 0 && std::isfinite(period_v)) || !std::isfinite(scale) ||
        !(t[0] <= start_ps && start_ps <= stop_ps && stop_ps <= t[count - 1]))
        throw std::invalid_argument("Window must be contained in the trace");
    for (std::size_t k = 0; k < count; ++k)
        if (!std::isfinite(t[k]) || (k && !(t[k] > t[k-1])) ||
            !std::isfinite(wave[k]) || !std::isfinite(mesh[k]) || !std::isfinite(extent[k]))
            throw std::invalid_argument("Nonfinite or unordered sample trace");

    WindowResult r{};
    r.period_v = period_v;
    r.worst_abs_v = -1;
    double last_time = start_ps, last_v = 0, area = 0;
    // right is the first knot >= x. For each decimation choose the
    // surrounding pair in the retained parity, preserving both endpoints.
    auto add = [&](double x, std::size_t right) {
        auto interpolate = [&](const double* data, int parity) {
            std::size_t hi = right;
            if (parity >= 0 && hi && hi + 1 < count && static_cast<int>(hi % 2) != parity)
                ++hi;
            if (x == t[hi]) return data[hi] * scale;
            auto lo = right - 1;
            if (parity >= 0 && lo && static_cast<int>(lo % 2) != parity) --lo;
            const double a = data[lo] * scale, b = data[hi] * scale;
            return a + (b - a) / (t[hi] - t[lo]) * (x - t[lo]);
        };
        const double v = interpolate(wave, -1);
        if (r.worst_abs_v < 0) r.min_v = r.max_v = v;
        r.min_v = std::min(r.min_v, v);
        r.max_v = std::max(r.max_v, v);
        if (std::abs(v) > r.worst_abs_v) {
            r.worst_abs_v = std::abs(v);
            r.worst_at_ps = x;
            r.worst_signed_v = v;
        }
        r.mesh_v = std::max(r.mesh_v, std::abs(interpolate(mesh, -1) - v));
        r.extent_v = std::max(r.extent_v, std::abs(interpolate(extent, -1) - v));
        for (int parity : {0, 1})
            r.decimation_v = std::max(r.decimation_v, std::abs(interpolate(wave, parity) - v));
        area += (x - last_time) * (last_v + v) * 0.5;
        last_time = x;
        last_v = v;
    };
    auto k = static_cast<std::size_t>(std::lower_bound(t, t + count, start_ps) - t);
    add(start_ps, k);
    if (stop_ps > start_ps) {
        if (t[k] == start_ps) ++k;
        for (; t[k] < stop_ps; ++k) add(t[k], k);
        add(stop_ps, k);
    }
    r.uniform_mean_v = start_ps == stop_ps ? last_v : area / (stop_ps - start_ps);
    r.observed_change_v = r.mesh_v + r.extent_v + r.decimation_v + period_v;
    if (!std::isfinite(r.observed_change_v) || !std::isfinite(r.uniform_mean_v) ||
        !std::isfinite(r.worst_abs_v))
        throw std::overflow_error("Invalid sampling-window result");
    return r;
}
} // namespace pcbphys::core
