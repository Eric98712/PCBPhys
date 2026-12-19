// SPDX-License-Identifier: GPL-3.0-only
#include "channel.hpp"
#include "period.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace pcbphys::si {
namespace {
constexpr unsigned count = 127;
constexpr double pi = 3.14159265358979323846;
constexpr double factor = 2.5631031310892007; // 2 Phi^-1(0.9)
constexpr auto pattern() {
    std::array<int, count> bits{};
    for (unsigned i = 0; i < count; ++i)
        bits[i] = i < 7 ? 1 : bits[i - 1] ^ bits[i - 7];
    return bits;
}
constexpr auto bits = pattern();

std::array<Complex, count> levels() {
    std::array<Complex, count> roots{}, coeff{};
    for (unsigned i = 0; i < count; ++i) roots[i] = std::polar(1.0, -2 * pi * i / count);
    for (unsigned k = 0; k < count; ++k) {
        for (unsigned i = 0; i < count; ++i) coeff[k] += (bits[i] - 0.5) * roots[(i * k) % count];
        // The rectangular hold gives exp(-ix) sin(x)/x, x=pi*k/127.
        // Its numerator repeats every 127 harmonics. Keep only 1/k dynamic.
        const double x = pi * k / count;
        coeff[k] *= std::polar(1.0, -x) * (std::sin(x) / pi);
    }
    return coeff;
}

std::vector<Complex> spectrum(const Drive& d, const std::vector<double>& f, double flight_ps) {
    static const auto source = levels();
    std::vector<Complex> c(f.size());
    c[0] = d.incident_v / (2 * count);
    const double tau = flight_ps * 1e-12;
    const bool short_line = 2 * pi * f.back() * tau < 2048;
    const auto step = std::polar(1.0, 2 * pi * f[1] * tau);
    Complex phase(1, 0);
    for (unsigned k = 1; k < c.size(); ++k) {
        if (short_line && k % 16) phase *= step;
        else phase = std::polar(1.0, 2 * pi * f[k] * tau);
        if (k % count == 0) continue;
        const double sigma = 2 * pi * f[k] * d.rise_ps * 1e-12 / factor;
        const double gain = d.incident_v / k * std::exp(-0.5 * sigma * sigma);
        c[k] = source[k % count] * gain * phase;
    }
    return c;
}

std::vector<double> waveform(const std::vector<Complex>& source, const Network& net,
                             unsigned j, unsigned bins, unsigned n) {
    std::vector<Complex> c(bins + 1);
    for (unsigned k = 0; k <= bins; ++k) c[k] = source[k] * net[k][j].through;
    return detail::period(c, n);
}

struct Power {
    double a, d;
    Complex b;
};

void inspect(Result& dst, const Medium& m, const Network& values) {
    // In a symmetric pair, the orthonormal modal transform preserves the
    // singular values. S* S splits into one Hermitian 2x2 block per mode.
    double largest = 0, max_off_diagonal_squared = 0;
    for (const auto& value : values) {
        Power p[2]{};
        for (unsigned j = 0; j < m.modes; ++j) {
            const auto& s = value[j];
            const double t = std::norm(s.through);
            const double a = std::norm(s.left) + t, d = std::norm(s.right) + t;
            const auto b = std::conj(s.left) * s.through + std::conj(s.through) * s.right;
            const double diff = (a - d) * 0.5;
            const double eig = 0.5 * (a + d) + std::sqrt(diff * diff + std::norm(b));
            if (!std::isfinite(eig)) throw Error(PCBPHYS_SI_NUMERICAL, "Nonfinite channel power");
            largest = std::max(largest, eig);
            p[j] = {a - 1, d - 1, b};
        }
        if (m.faces) continue;
        // Transform the energy residual back to the physical conductor basis.
        for (unsigned j = 0; j < m.modes; ++j) {
            const double sign = j ? -1 : 1;
            dst.unitarity_max_abs = std::max({
                dst.unitarity_max_abs, std::abs(p[0].a + sign * p[1].a) / m.modes,
                std::abs(p[0].d + sign * p[1].d) / m.modes});
            max_off_diagonal_squared = std::max(max_off_diagonal_squared, std::norm(p[0].b + sign * p[1].b));
        }
    }
    dst.max_singular_value = std::sqrt(largest);
    dst.unitarity_max_abs = std::max(dst.unitarity_max_abs, std::sqrt(max_off_diagonal_squared) / m.modes);
}

double network_delta(const Network& ref, const Network& alt, unsigned j) {
    double v = 0;
    for (unsigned i = 0; i < ref.size(); ++i) {
        const auto& a = ref[i][j];
        const auto& b = alt[i][j];
        v = std::max({v, std::norm(a.left - b.left), std::norm(a.right - b.right),
                      std::norm(a.through - b.through)});
    }
    return std::sqrt(v);
}

double crossing(const std::vector<double>& y, int n, int direction) {
    double nearest = n / 2;
    for (unsigned i = 0; i < count; ++i) {
        const int mid = static_cast<int>(i) * n + n / 2;
        const double sign = bits[i] ? 1.0 : -1.0;
        for (int k = 1; k <= n / 2 && k - 1 < nearest; ++k) {
            const int pos = mid + direction * k;
            const double value = sign * y[pos == static_cast<int>(y.size()) ? 0 : pos];
            if (value <= 0) {
                const double prev = sign * y[pos - direction];
                nearest = std::min(nearest, k - 1 + prev / (prev - value));
                break;
            }
        }
    }
    return direction * nearest / n;
}

void measure(Result& r, const std::vector<double>& y, unsigned n) {
    r.min_high_v = std::numeric_limits<double>::infinity();
    r.max_low_v = -r.min_high_v;
    for (unsigned i = 0; i < count; ++i) {
        const double center = y[i * n + n / 2];
        if (bits[i] && center < r.min_high_v) {
            r.min_high_bit = i;
            r.min_high_v = center;
        }
        if (!bits[i] && center > r.max_low_v) {
            r.max_low_bit = i;
            r.max_low_v = center;
        }
        if (bits[i] ? center <= 0 : center >= 0) ++r.missed_bits;
    }
    if (!r.missed_bits) {
        r.left_ui = crossing(y, static_cast<int>(n), -1);
        r.right_ui = crossing(y, static_cast<int>(n), 1);
    }
}

void compare(Eye& output, unsigned index, const std::vector<double>& y) {
    Result other{};
    double delta = 0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        const double d = std::abs(y[i] - output.period_v[i]);
        if (!std::isfinite(d)) throw Error(PCBPHYS_SI_NUMERICAL, "Nonfinite comparison waveform");
        delta = std::max(delta, d);
    }
    measure(other, y, output.plan.samples_per_ui);
    const auto& r = output.result;
    const double a = r.min_high_v - r.max_low_v, b = other.min_high_v - other.max_low_v;
    output.result.change[index] = {
        delta, std::abs(std::max(0.0, a) - std::max(0.0, b)), std::abs(a - b),
        std::abs((r.right_ui - r.left_ui) - (other.right_ui - other.left_ui))};
}

double impedance(const Line& line, unsigned mode) {
    return (mode + 1) * std::sqrt(line.l_h_m[mode] / line.c_f_m[mode]);
}

} // namespace

Plan plan(const Drive& d) {
    unsigned n = d.min_samples_per_ui;
    if (!(d.bitrate_bps >= 1 && d.bitrate_bps <= 1e12 && d.rise_ps >= 2.5 && d.rise_ps <= 1e7 &&
          d.incident_v >= 1e-9 && d.incident_v <= 1e4 && n >= 64 && n <= 4096 && !(n & (n - 1))))
        throw Error(PCBPHYS_SI_INVALID, "Invalid NRZ drive");
    const double required = std::ceil(32 * (1e12 / d.bitrate_bps) / d.rise_ps);
    if (required > 4096) throw Error(PCBPHYS_SI_SAMPLING, "Insufficient edge sampling budget");
    while (n < required) n *= 2;
    const double spacing = d.bitrate_bps / count;
    const auto bins = static_cast<unsigned>(2.2e12 / (spacing * d.rise_ps));
    const auto lower = static_cast<unsigned>(1.8e12 / (spacing * d.rise_ps));
    if (bins == 0) throw Error(PCBPHYS_SI_BANDWIDTH, "Bandwidth below PRBS fundamental");
    // A full period contains 64 transitions. Bound the omitted harmonics
    // by the first term plus a Gaussian tail integral, assuming passivity.
    const double t = 2 * pi * spacing * (bins + 1) * d.rise_ps * 1e-12 / factor;
    const double x = 0.5 * t * t;
    const double tail = 64 / pi * std::exp(-x) * (1.0 / (bins + 1) + 0.5 / x);
    return {spacing, tail, n, bins, lower};
}

Eye eye(const Medium& m, const Variants& lines, const Drive& d) {
    Eye out{};
    out.plan = plan(d);
    const auto& p = out.plan;
    const unsigned n = p.samples_per_ui;
    validate_sections(m, lines);
    std::vector<double> f(p.bins + 1);
    for (unsigned k = 0; k <= p.bins; ++k) f[k] = k * p.spacing_hz;
    const auto nominal = network(m, lines[0], f);
    const unsigned j = m.modes - 1;
    auto& r = out.result;
    inspect(r, m, nominal);
    r.dc_transmission = nominal[0][j].through.real();
    for (const auto& a : lines[0])
        r.nominal_flight_ps += a.length_mm * 1e9 * std::sqrt(a.l_h_m[j] * a.c_f_m[j]);
    if (!std::isfinite(r.nominal_flight_ps))
        throw Error(PCBPHYS_SI_NUMERICAL, "Unrepresentable flight time");
    const auto source = spectrum(d, f, r.nominal_flight_ps);
    out.period_v = waveform(source, nominal, j, p.bins, n);
    double total = 0;
    for (double v : out.period_v) total += v;
    if (!std::isfinite(total)) throw Error(PCBPHYS_SI_NUMERICAL, "Nonfinite PRBS period");
    r.period_mean_v = total / out.period_v.size();
    measure(r, out.period_v, n);
    for (unsigned i = 1; i <= 2; ++i) {
        const auto alt = network(m, lines[i], f);
        (i == 1 ? r.mesh_s_change_abs : r.extent_s_change_abs) = network_delta(nominal, alt, j);
        // Reuse the nominal alignment, including for both field perturbations.
        compare(out, i - 1, waveform(source, alt, j, p.bins, n));
    }
    for (std::size_t k = 0; k < lines[0].size(); ++k) {
        const auto& a = lines[0][k];
        out.sections.push_back({impedance(a, j), impedance(lines[1][k], j), impedance(lines[2][k], j),
                                a.length_mm * 1e9 * std::sqrt(a.l_h_m[j] * a.c_f_m[j])});
    }
    compare(out, 2, waveform(source, nominal, j, p.lower_bins, n));
    const auto& y = out.period_v;
    for (unsigned phase = 0; phase < 2; ++phase) {
        auto coarse = y;
        for (std::size_t i = 1 - phase; i < y.size(); i += 2)
            coarse[i] = 0.5 * (y[i ? i - 1 : y.size() - 1] + y[i + 1 == y.size() ? 0 : i + 1]);
        compare(out, 3 + phase, coarse);
    }
    return out;
}
} // namespace pcbphys::si
