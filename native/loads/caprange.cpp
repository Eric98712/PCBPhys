// SPDX-License-Identifier: GPL-3.0-only
// Search the full far-end shunt capacitance interval on one finite SI grid.
// Bounds apply to piecewise-linear samples of this band-limited response.
#include "common.hpp"
#include "../core/fft.hpp"
#include "../core/sampling.hpp"
#include <array>
#include <sstream>
#include <vector>

namespace pcbphys::loads {
namespace {
using Transient = pcbphys_loads_transient;
using Sample = pcbphys_loads_sample;
using Interval = pcbphys_loads_interval;
using Summary = pcbphys_loads_range;
using Steps = std::array<std::vector<double>, 2>;
constexpr double pad = 5e-12;
constexpr std::size_t pretrigger = 4 * 64;

void validate(const Transient& x) {
    require(x.nominal && x.coarse && x.smaller && x.times_ps &&
            x.samples >= pretrigger + 1 && x.samples <= 32768 + pretrigger + 1 &&
            x.nfft <= 262144 && !(x.nfft % 2) && x.nfft / 2 >= x.samples &&
            x.bins >= 2 && x.bins < x.nfft / 2 && x.each_ri == x.bins * 32,
            "Invalid capacitance scan grid");
    auto n = x.nfft;
    for (const auto factor : {2, 3, 5})
        while (!(n % factor)) n /= factor;
    require(n == 1, "Expected a 2/3/5-smooth transform length");
    require(between(x.rise_ps, 2.5, 1e7) && between(x.incident_v, 1e-9, 1e4) &&
            between(x.reference_ohm, 0.1, 1e5) && between(x.near_ohm, 0.01, 1e10) &&
            between(x.far_ohm, 0.01, 1e10) && between(x.near_pf, 0, 1e6) &&
            std::abs(x.dt_s - x.rise_ps / 64 * 1e-12) <= x.dt_s * 1e-12 &&
            x.dt_s > 0 && std::isfinite(x.dt_s) &&
            std::abs(x.sigma_s * 2.5631031310892007 - x.rise_ps * 1e-12) <= x.sigma_s * 1e-12 &&
            x.sigma_s > 0 && std::isfinite(x.sigma_s),
            "Invalid incident edge or victim load");
    const double expected = (2.2e12 / x.rise_ps) * x.dt_s * x.nfft;
    require(std::abs(double(x.bins - 1) - std::floor(expected)) < 0.5,
            "Expected harmonics through 2.2 / rise time");
    require(between(x.nominal_pf, x.lo_pf, x.hi_pf) && x.lo_pf >= 0 &&
            x.hi_pf <= 1e6 && x.lo_pf < x.hi_pf && x.far_port <= 1 &&
            x.max_intervals >= 2 && x.max_intervals <= 4096 &&
            x.step_atol > 0 && x.step_atol <= 0.1 &&
            x.resolution_v > 0 && std::isfinite(x.resolution_v) &&
            x.wrap_floor >= 0 && std::isfinite(x.wrap_floor),
            "Invalid capacitance interval or screen");
    for (std::size_t i = 0; i < x.samples; ++i) {
        const double target = (static_cast<double>(i) - pretrigger) * (x.rise_ps / 64);
        require(std::abs(target - x.times_ps[i]) <= x.rise_ps * 1e-12,
                "Inconsistent capacitance scan time axis");
    }
    require(x.start_ps >= x.times_ps[0] && x.stop_ps <= x.times_ps[x.samples - 1] &&
            x.start_ps <= x.stop_ps, "Sampling window outside record");
    for (const auto* matrix : {x.nominal, x.coarse, x.smaller})
        for (std::size_t i = 0; i < x.each_ri; ++i)
            require(std::isfinite(matrix[i]), "Nonfinite four-port matrix");
}

struct Bin {
    Z a, b;                         // shared denominator a + C*b
    std::array<Z, 2> alpha, beta;   // near, far numerator alpha + C*beta
    double integral, weight;
};

struct Transfer {
    const std::size_t nfft;
    std::vector<Bin> bins;
    double determinant_floor = std::numeric_limits<double>::infinity();

    Transfer(const Transient& x, const double* matrix, std::size_t stride = 1)
        : nfft(x.nfft / stride), bins((x.bins - 1) / stride + 1) {
        const double y0 = x.reference_ohm / x.far_ohm;
        for (std::size_t k = 0; k < bins.size(); ++k) {
            const auto* s = matrix + k * stride * 32;
            const Z rn = get(s, 5), rf = get(s, 15);
            const Z nf = get(s, 7), fn = get(s, 13);
            const Z near = get(s, 4), far = get(s, 12);
            const double omega = tau * (k / (nfft * x.dt_s));
            const Z y1(0, x.reference_ohm * omega * 1e-12);
            const Z yn = x.reference_ohm / x.near_ohm + y1 * x.near_pf;
            const Z gn = (1.0 - yn) / (1.0 + yn);

            // Clear (1+y0+y1*C) once for BOTH loaded ports. Factoring each
            // separately would lose the common determinant and its pole test.
            const Z p = 1.0 - rn * gn;
            const Z q = p * rf + nf * fn * gn;
            Bin& bin = bins[k];
            bin.a = p - q + (p + q) * y0;
            bin.b = (p + q) * y1;
            const double floor = closest(bin.a, bin.b, x.lo_pf, x.hi_pf) / mag(1.0 + y0 + y1 * x.hi_pf);
            ensure(std::isfinite(floor) && floor >= 1e-7,
                   "Unresolved victim determinant over the requested capacitances");
            determinant_floor = std::min(determinant_floor, floor);
            const Z u = (1.0 + gn) * near;
            const Z v = (1.0 + gn) * (nf * far - rf * near);
            bin.alpha = {u + v + (u - v) * y0, 2.0 * (p * far + fn * gn * near)};
            bin.beta = {(u - v) * y1, Z{}};
            const double qf = omega * x.sigma_s;
            const double gaussian = std::exp(-0.5 * qf * qf);
            bin.integral = k ? gaussian / omega : 0;
            // |b*(alpha*b-beta*a)| times the Fourier weight. Each real
            // frequency pair and subtraction of the pretrigger value cost 2.
            double worst = 0;
            for (int j = 0; j < 2; ++j) {
                const double mag_res = mag(bin.b * (bin.alpha[j] * bin.b - bin.beta[j] * bin.a));
                ensure(std::isfinite(mag_res) && valid(bin.alpha[j]) && valid(bin.beta[j]),
                       "Nonfinite capacitance response");
                worst = std::max(worst, mag_res);
            }
            bin.weight = k ? worst * (4 * gaussian / (omega * nfft * x.dt_s)) : 0;
            ensure(std::isfinite(bin.weight), "Nonfinite capacitance response");
        }
    }

    double residual(double lo, double hi) const {
        // The denominator minimum is taken on the whole interval. The
        // displacement product |(C-lo)*(C-hi)| is at most (hi-lo)^2/4.
        double sum = 0;
        for (const auto& x : bins) {
            const double ends = mag((x.a + lo * x.b) * (x.a + hi * x.b));
            sum += x.weight / (ends * closest(x.a, x.b, lo, hi));
        }
        const double value = (hi - lo) * (hi - lo) * 0.25 * sum + pad;
        ensure(std::isfinite(value), "Nonfinite segment estimate");
        return value;
    }

    Steps wave(double pf, const Transient& x, const core::InversePlan& plan,
               double* wrap = nullptr) const {
        Steps steps;
        std::vector<Z> spectrum(bins.size());
        for (int port = 0; port < 2; ++port) {
            const double dc = (bins[0].alpha[port] / bins[0].a).real();
            for (std::size_t k = 1; k < bins.size(); ++k) {
                const auto& bin = bins[k];
                const Z h = (bin.alpha[port] + bin.beta[port] * pf) / (bin.a + bin.b * pf);
                spectrum[k] = h * Z(0, -bin.integral);
            }
            const auto raw = plan.irfft(spectrum);
            const double start = raw[nfft - pretrigger] / x.dt_s;
            auto& out = steps[port];
            out.resize(x.samples);
            for (std::size_t i = 0; i < x.samples; ++i) {
                const std::size_t ix = i < pretrigger ? nfft - pretrigger + i : i - pretrigger;
                out[i] = (raw[ix] / x.dt_s - start) + dc * (double(i) / nfft);
                ensure(std::isfinite(out[i]), "Nonfinite passive response");
            }
            if (wrap) {
                // The short FFT keeps exactly the even harmonics. Hence
                // I_short(t) = I(t) + I(t + T/2), with the restored DC ramp
                // doubled. Only the shifted term remains in short - main.
                const auto offset = nfft / 2 - pretrigger;
                const double initial = raw[offset] / x.dt_s;
                for (std::size_t i = 0; i < x.samples; ++i) {
                    const double difference =
                        raw[offset + i] / x.dt_s - initial + dc * (double(i) / nfft);
                    ensure(std::isfinite(difference), "Nonfinite half-period response");
                    *wrap = std::max(*wrap, std::abs(difference));
                }
            }
        }
        return steps;
    }
};

using Screens = std::array<double, 6>;
struct PointData {
    Sample reading;
    Screens screens;
};

struct Search {
    const Transient& x;
    const core::InversePlan plan;
    const std::array<Transfer, 4> curves;
    explicit Search(const Transient& input)
        : x(input), plan(x.nfft), curves{Transfer(x, x.nominal), Transfer(x, x.coarse),
                           Transfer(x, x.smaller), Transfer(x, x.nominal, 2)} {}

    PointData point(double pf) const {
        Screens tests{x.wrap_floor, 0., 0., 0., 0., 0.};
        const auto main = curves[0].wave(pf, x, plan, &tests[0]);
        const auto mesh = curves[1].wave(pf, x, plan), small = curves[2].wave(pf, x, plan);
        for (int port = 0; port < 2; ++port) {
            const auto& ref = main[port];
            for (std::size_t i = 0; i < x.samples; ++i) {
                const double v = ref[i];
                if (x.times_ps[i] < -2 * x.rise_ps) tests[1] = std::max(tests[1], std::abs(v));
                if (i + 16 >= x.samples) tests[2] = std::max(tests[2], std::abs(v));
                tests[3] = std::max(tests[3], std::abs(v - mesh[port][i]));
                tests[4] = std::max(tests[4], std::abs(v - small[port][i]));
                if (i && i + 1 < x.samples)
                    tests[5] = std::max(tests[5], std::abs(v - (ref[i-1] + ref[i+1]) * 0.5));
            }
        }
        if (*std::max_element(tests.begin(), tests.end()) > x.step_atol) {
            std::ostringstream msg;
            msg.precision(12);
            msg << "Loaded waveform screen failed at " << pf << " pF";
            throw Failure(PCBPHYS_LOADS_TIME_SCREEN, msg.str());
        }
        const auto j = x.far_port;
        const auto stats = core::sample(x.times_ps, main[j].data(), mesh[j].data(), small[j].data(),
                                        x.samples, tests[0] * x.incident_v,
                                        x.start_ps, x.stop_ps, x.incident_v);
        return {{pf, stats.worst_abs_v, stats.observed_change_v, stats.worst_at_ps}, tests};
    }

    Interval cell(const PointData& a, const PointData& b) const {
        const auto& lo = a.reading;
        const auto& hi = b.reading;
        const auto residual = [&](int j) { return curves[j].residual(lo.pf, hi.pf); };
        const double m = residual(0), c = residual(1), e = residual(2), s = residual(3);
        const Screens err{m + s, m, m, m + c, m + e, 2 * m};
        double screen = 0;
        for (std::size_t j = 0; j < err.size(); ++j)
            screen = std::max(screen, std::max(a.screens[j], b.screens[j]) + err[j]);
        const double chord = x.incident_v * m;
        const double upper = std::max(lo.peak_v, hi.peak_v) + chord;
        const double guarded = std::max(lo.peak_v + lo.change_v, hi.peak_v + hi.change_v) +
            x.incident_v * (m + (m + c) + (m + e) + 2 * m + (m + s));
        ensure(std::isfinite(screen + upper + guarded), "Nonfinite segment estimate");
        return {lo.pf, hi.pf, chord, upper, guarded, screen};
    }

    void run(Sample* points, Interval* intervals, Summary& out) const {
        std::vector<PointData> knots;
        std::vector<Interval> leaves;
        knots.push_back(point(x.lo_pf));
        if (x.lo_pf < x.nominal_pf && x.nominal_pf < x.hi_pf)
            knots.push_back(point(x.nominal_pf));
        knots.push_back(point(x.hi_pf));
        for (std::size_t i = 1; i < knots.size(); ++i)
            leaves.push_back(cell(knots[i-1], knots[i]));

        // Subdivide breadth first as in the reference implementation. Never
        // discard unresolved cells when a point exceeds the sample budget.
        const double floor_pad = x.incident_v * pad;
        while (true) {
            double lower = 0, plus = 0;
            for (const auto& item : knots) {
                lower = std::max(lower, item.reading.peak_v);
                plus = std::max(plus, item.reading.peak_v + item.reading.change_v);
            }
            lower -= floor_pad;
            plus -= floor_pad;
            const auto split = [&](const Interval& leaf) {
                return leaf.screen > x.step_atol || leaf.upper_v - lower > x.resolution_v ||
                       leaf.guarded_v - plus > x.resolution_v;
            };
            const auto active = std::count_if(leaves.begin(), leaves.end(), split);
            if (!active) break;
            if (leaves.size() + active > x.max_intervals)
                throw Failure(PCBPHYS_LOADS_SUBDIVISION, "Unresolved after " +
                    std::to_string(leaves.size()) + " intervals, limit " + std::to_string(x.max_intervals));
            std::vector<PointData> next;
            std::vector<Interval> children;
            next.reserve(knots.size() + active);
            children.reserve(leaves.size() + active);
            next.push_back(knots.front());
            for (std::size_t i = 0; i < leaves.size(); ++i) {
                if (split(leaves[i])) {
                    const auto& leaf = leaves[i];
                    const double mid = (leaf.lo_pf + leaf.hi_pf) / 2;
                    ensure(leaf.lo_pf < mid && mid < leaf.hi_pf, "Unresolved capacitance spacing");
                    next.push_back(point(mid));
                    children.push_back(cell(knots[i], next.back()));
                    children.push_back(cell(next.back(), knots[i+1]));
                } else children.push_back(leaves[i]);
                next.push_back(knots[i + 1]);
            }
            knots.swap(next);
            leaves.swap(children);
        }
        out.intervals = static_cast<std::uint32_t>(leaves.size());
        out.determinant_floor = curves[0].determinant_floor;
        for (const auto& curve : curves)
            out.determinant_floor = std::min(out.determinant_floor, curve.determinant_floor);
        for (std::uint32_t i = 0; i < knots.size(); ++i) {
            points[i] = knots[i].reading;
            if (points[i].peak_v > points[out.peak_index].peak_v) out.peak_index = i;
            const auto& worst = points[out.screened_index];
            if (points[i].peak_v - points[i].change_v > worst.peak_v - worst.change_v)
                out.screened_index = i;
        }
        const auto& witness = points[out.screened_index];
        out.peak_lower_v = std::max(0., points[out.peak_index].peak_v - floor_pad);
        out.screened_floor_v = std::max(0., witness.peak_v - witness.change_v - 9 * floor_pad);
        for (std::size_t i = 0; i < leaves.size(); ++i) {
            intervals[i] = leaves[i];
            out.peak_upper_v = std::max(out.peak_upper_v, leaves[i].upper_v);
            out.screened_ceiling_v = std::max(out.screened_ceiling_v, leaves[i].guarded_v);
            out.time_screen_max = std::max(out.time_screen_max, leaves[i].screen);
        }
    }
};

}  // namespace
}  // namespace pcbphys::loads

extern "C" int pcbphys_loads_caprange(
    const pcbphys_loads_transient* input, pcbphys_loads_sample* points, size_t point_count,
    pcbphys_loads_interval* intervals, size_t interval_count, pcbphys_loads_range* out,
    char* detail, size_t detail_size) {
    using namespace pcbphys::loads;
    return checked([&] {
        require(input && points && intervals && out && point_count > input->max_intervals &&
                interval_count >= input->max_intervals, "Missing or short capacitance output buffers");
        validate(*input);
        *out = {};
        Search(*input).run(points, intervals, *out);
    }, detail, detail_size);
}
