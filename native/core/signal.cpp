// SPDX-License-Identifier: GPL-3.0-only
#include "signal.hpp"
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace pcbphys::core {
namespace {
using C = si::Complex;
constexpr double tau = 6.283185307179586476925286766559;
constexpr double ratio = 2.5631031310892007; // 2 * Phi^-1(0.9)
constexpr double c0 = 299792458.0;
constexpr std::size_t offset = 256; // 4 * 64 samples per rise
constexpr std::size_t max_samples = 32768 + offset + 1;

void require(bool good, const char* message) {
    if (!good) throw std::invalid_argument(message);
}
void valid(bool good, const char* message) {
    if (!good) throw std::domain_error(message);
}

bool same(const si::Line& x, const si::Line& y) {
    if (x.length_mm != y.length_mm || x.width_mm != y.width_mm ||
        x.thickness_mm != y.thickness_mm) return false;
    for (unsigned j = 0; j < 2; ++j)
        if (x.l_h_m[j] != y.l_h_m[j] || x.c_f_m[j] != y.c_f_m[j] ||
            x.csub_f_m[j] != y.csub_f_m[j]) return false;
    return true;
}

si::TwoPort connect(const si::TwoPort& a, const si::TwoPort& b) {
    const C den = 1.0 - a.right * b.left;
    valid(std::norm(den) >= 1e-24, "Near-singular scattering cascade");
    const auto inverse = std::conj(den) / std::norm(den);
    const si::TwoPort r{
        a.left + a.through * a.through * b.left * inverse,
        a.through * b.through * inverse,
        b.right + b.through * b.through * a.right * inverse};
    valid(std::isfinite(std::norm(r.left) + std::norm(r.right) + std::norm(r.through)),
          "Nonfinite connection");
    return r;
}

unsigned smooth(unsigned n) {
    // Match scipy.fft.next_fast_len(real=True) on the supported interval.
    for (;; ++n) {
        auto rem = n;
        for (unsigned p : {2u, 3u, 5u})
            while (rem % p == 0) rem /= p;
        if (rem == 1) return n;
    }
}

using Transfer = std::array<C, 8>;
Transfer transfer(const si::Modal& m, double omega, const si::Medium& env, const Victim* load) {
    const auto& e = m[0];
    if (env.modes == 1) return {e.left, e.through};
    const auto& o = m[1];
    const C r1 = 0.5 * (e.left + o.left), through = 0.5 * (e.through + o.through);
    const C near_wave = 0.5 * (e.left - o.left), far_wave = 0.5 * (e.through - o.through);
    Transfer h{r1, through, near_wave, far_wave, o.left, o.through};
    if (!load) return h;

    auto gamma = [&](double r, double pf) {
        const C y = env.reference_ohm * C(1.0 / r, omega * pf * 1e-12);
        return (1.0 - y) / (1.0 + y);
    };
    const C gn = gamma(load->near_ohm, load->near_pf), gf = gamma(load->far_ohm, load->far_pf);
    const C r2 = 0.5 * (e.right + o.right);
    const C a = 1.0 - r1 * gn, d = 1.0 - r2 * gf;
    const C det = a * d - through * through * gn * gf;
    valid(std::abs(det) >= 1e-9, "Ill-conditioned passive victim terminations");
    h[6] = (1.0 + gn) * (d * near_wave + through * gf * far_wave) / det;
    h[7] = (1.0 + gf) * (a * far_wave + through * gn * near_wave) / det;
    return h;
}
} // namespace

si::Line project(unsigned modes, double length_mm, double width_mm, double thickness_mm,
                 double max_er, const std::vector<double>& fields) {
    require((modes == 1 || modes == 2) && fields.size() == 3 * modes * modes &&
            max_er >= 1 && max_er <= 30 && length_mm >= 1e-5 && length_mm <= 1e5 &&
            width_mm >= 1e-5 && width_mm <= 300 && thickness_mm >= 0 && thickness_mm <= 10,
            "Invalid cross-section parameters");
    for (double value : fields) require(std::isfinite(value), "Nonfinite Maxwell matrix");
    si::Line line{};
    line.length_mm = length_mm;
    line.width_mm = width_mm;
    line.thickness_mm = thickness_mm;
    auto value = [&](unsigned k, unsigned mode) {
        const auto* x = &fields[k * modes * modes];
        if (modes == 1) return x[0];
        for (unsigned i : {0u, 1u})
            valid(std::abs(x[i] - x[3-i]) <= 1e-10 * std::min(std::abs(x[i]), std::abs(x[3-i])),
                  "Expected mirror-symmetric matrices");
        return mode == 0 ? x[0] + x[1] : x[0] - x[1];
    };
    for (unsigned j = 0; j < modes; ++j) {
        const double air = value(0, j), loaded = value(1, j), dielectric = value(2, j);
        valid(air > 0 && loaded >= air * (1 - 1e-9) && loaded <= max_er * air * (1 + 1e-9)
              && dielectric >= 0 && dielectric <= loaded * (1 + 1e-9),
              "Invalid dielectric field or modal energy");
        line.l_h_m[j] = 1.0 / (c0 * c0 * air);
        line.c_f_m[j] = loaded;
        line.csub_f_m[j] = dielectric;
        valid(std::isfinite(loaded + dielectric + line.l_h_m[j]) && line.l_h_m[j] > 0,
              "Unrepresentable modal parameters");
    }
    return line;
}

const si::Network& update(SignalSession& session, const si::Medium& env,
                          const si::Channel& lines, const std::vector<double>& hz) {
    require(!lines.empty() && lines.size() <= 128 && !hz.empty() && hz.size() <= 65536,
            "Invalid channel dimensions");
    const std::vector<double> key{env.reference_ohm, env.rho_ohm_m, env.return_factor,
        env.tan_delta, env.reference_hz, env.low_hz, env.high_hz,
        double(env.modes), double(env.faces)};
    auto leaf = [&](const si::Line& section) { return si::network(env, {section}, hz); };
    auto join = [&](const si::Modal& left, const si::Modal& right) {
        si::Modal z{};
        for (unsigned j = 0; j < env.modes; ++j) z[j] = connect(left[j], right[j]);
        return z;
    };
    return session.evaluate(lines, hz, key, same, leaf, join,
                            [&] { return si::network(env, lines, hz); });
}

TimeGrid time_grid(double rise_ps, double delay_ps, double window_ps) {
    require(rise_ps >= 2.5 && rise_ps <= 1e7 && std::isfinite(delay_ps) && delay_ps >= 0 &&
            window_ps >= 0 && window_ps <= 1e9, "Invalid edge dimensions");
    if (!window_ps) window_ps = 8 * delay_ps + 6 * rise_ps;
    valid(window_ps >= 2 * delay_ps + 3 * rise_ps, "Step window too short");
    const auto end = std::ceil(window_ps / (rise_ps / 64));
    valid(end <= 32768, "Step window too long");
    auto last = static_cast<unsigned>(end);
    return {rise_ps / 64 * 1e-12, rise_ps * 1e-12 / ratio, 2.2e12 / rise_ps,
            last + 257, 2 * smooth(2 * (last + 512))};
}

Step step(const si::Medium& env, const si::Channel& lines, const TimeGrid& g,
          const Victim* victim, bool check_period, SignalSession* session) {
    require(g.samples >= 449 && g.samples <= max_samples &&
            g.nfft == 2 * smooth(2 * (g.samples + 255)) &&
            g.dt_s > 0 && g.sigma_s > 0 && g.bandwidth_hz > 0 &&
            std::abs(g.sigma_s / g.dt_s * ratio - 64) < 1e-10 &&
            std::abs(g.bandwidth_hz * g.dt_s * 64 - 2.2) < 1e-10,
            "Inconsistent step plan");
    if (victim) {
        auto ok = [](double r, double pf) {
            return r >= 0.01 && r <= 1e10 && pf >= 0 && pf <= 1e6;
        };
        require(env.modes == 2 && ok(victim->near_ohm, victim->near_pf) &&
                ok(victim->far_ohm, victim->far_pf), "Invalid victim terminations");
    }
    const auto n = g.nfft, count = g.samples;
    const auto bins = static_cast<std::size_t>(g.bandwidth_hz * g.dt_s * n);
    std::vector<double> hz(bins + 1);
    for (std::size_t k = 0; k <= bins; ++k) hz[k] = k / (g.dt_s * n);
    si::Network temp;
    if (!session) temp = si::network(env, lines, hz);
    const auto& modal = session ? update(*session, env, lines, hz) : temp;
    Step result;
    result.channels = env.modes == 1 ? 2 : victim ? 8 : 6;
    result.values.resize(result.channels * count);
    auto& checks = result.checks;
    checks.period_ps = n * g.dt_s * 1e12;
    checks.frequency_step_hz = hz[1];
    checks.highest_bin_hz = hz.back();
    const auto dc = transfer(modal[0], 0, env, victim);
    std::vector<Transfer> coefficients(bins + 1);
    for (std::size_t k = 1; k <= bins; ++k) {
        const double w = tau * hz[k], x = w * g.sigma_s;
        const C factor(0, -std::exp(-0.5 * x * x) / w);
        const auto h = transfer(modal[k], w, env, victim);
        for (std::size_t row = 0; row < result.channels; ++row)
            coefficients[k][row] = h[row] * factor;
    }
    const InversePlan full(n);
    std::optional<InversePlan> half;
    if (check_period) half.emplace(n / 2);
    for (std::size_t row = 0; row < result.channels; ++row) {
        double* data = result.values.data() + row * count;
        // Half-period comparison uses the even bins, preserving identical
        // physical bandwidth and avoiding a second network evaluation.
        for (unsigned stride = 1; stride <= (check_period ? 2u : 1u); ++stride) {
            const auto len = n / stride;
            std::vector<C> spectrum(bins / stride + 1);
            for (std::size_t k = 1; k < spectrum.size(); ++k)
                spectrum[k] = coefficients[k * stride][row];
            auto integral = (stride == 1 ? full : *half).irfft(spectrum);
            const double base = integral[len - offset] / g.dt_s;
            for (std::size_t i = 0; i < count; ++i) {
                const auto k = i < offset ? len + i - offset : i - offset;
                const double v = integral[k] / g.dt_s - base + dc[row].real() * (double(i) / len);
                valid(std::isfinite(v), "Nonfinite step response");
                if (stride == 1) {
                    data[i] = v;
                    if (i < 128)
                        checks.precursor_max_abs = std::max(checks.precursor_max_abs, std::abs(v));
                } else {
                    checks.wrap_change_abs = std::max(checks.wrap_change_abs, std::abs(v - data[i]));
                }
            }
        }
    }
    return result;
}

Peaks peaks(const double* waves, std::size_t channels, std::size_t count, double amplitude) {
    require(waves && (channels == 2 || channels == 6 || channels == 8) && count &&
            count <= max_samples && amplitude >= 1e-9 && amplitude <= 1e4,
            "Invalid peak input");
    Peaks result{};
    result.max_through_v = waves[count] * amplitude;
    auto extrema = [&](std::size_t row) {
        const auto* w = waves + row * count;
        auto at = std::size_t{0};
        for (std::size_t i = 0; i < count; ++i) {
            valid(std::isfinite(w[i]), "Invalid wave");
            if (std::abs(w[i]) > std::abs(w[at])) at = i;
            if (row == 1) result.max_through_v = std::max(result.max_through_v, w[i] * amplitude);
        }
        return at;
    };
    for (std::size_t row = 0; row < channels; ++row) {
        const auto index = extrema(row);
        const double x = waves[row*count+index];
        if (row == 0) result.max_reflected_fraction = std::abs(x);
        if (row == 4) result.max_differential_reflected_fraction = std::abs(x);
        if (row == 2 || row == 3 || row >= 6) {
            const auto k = row >= 6 ? row - 4 : row - 2;
            result.signed_v[k] = x * amplitude;
            result.at[k] = static_cast<std::uint32_t>(index);
        }
    }
    return result;
}

void tdr(const double* rho, std::size_t samples, double zref, double* output) {
    require(rho && output && samples && samples <= max_samples && zref > 0 && zref <= 2e5,
            "Invalid TDR input");
    for (std::size_t i = 0; i < samples; ++i) {
        const auto r = rho[i];
        valid(std::isfinite(r), "Invalid TDR reflection");
        output[i] = std::abs(r) < 1 - 1e-9
            ? zref * (1 + r) / (1 - r) : std::numeric_limits<double>::quiet_NaN();
    }
}
} // namespace pcbphys::core
