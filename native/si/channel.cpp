// SPDX-License-Identifier: GPL-3.0-only
#include "channel.hpp"
#include <cmath>

namespace pcbphys::si {
namespace {
constexpr double pi = 3.14159265358979323846;
constexpr double mu0 = 1.25663706127e-6; // CODATA 2022, H/m

bool between(double x, double lo, double hi) {
    return x >= lo && x <= hi;
}

void require(bool ok, const char* what) {
    if (!ok) throw Error(PCBPHYS_SI_INVALID, what);
}

void validate(const Medium& m, const Channel& lines) {
    require(m.modes == 1 || m.modes == 2, "Expected one or two modes");
    require(between(m.reference_ohm, 0.1, 1e5), "Invalid reference resistance");
    require(!lines.empty() && lines.size() <= 128, "Expected 1 to 128 sections");
    if (m.faces == 0) {
        require(m.rho_ohm_m == 0 && m.return_factor == 0 && m.tan_delta == 0 &&
                m.reference_hz == 0 && m.low_hz == 0 && m.high_hz == 0, "Ambiguous loss fields");
    } else {
        require(m.faces <= 2 && between(m.rho_ohm_m, 1e-10, 1e-4) &&
                between(m.return_factor, 0, 10) && between(m.tan_delta, 0, 0.1) &&
                between(m.low_hz, 1, 1e12) && between(m.high_hz, 1e6, 1e15) &&
                m.low_hz < m.reference_hz && m.reference_hz < m.high_hz && m.reference_hz <= 1e13 &&
                std::log(m.high_hz / m.low_hz) >= 1, "Invalid loss model");
    }
    for (const auto& a : lines) {
        require(between(a.length_mm, 1e-5, 1e5) && between(a.width_mm, 1e-5, 300) &&
                between(a.thickness_mm, 0, 10) && (!m.faces || a.thickness_mm > 0),
                "Invalid section dimensions");
        for (unsigned j = 0; j < m.modes; ++j) {
            require(a.l_h_m[j] > 0 && std::isfinite(a.l_h_m[j]) &&
                    a.c_f_m[j] > 0 && std::isfinite(a.c_f_m[j]) &&
                    between(a.csub_f_m[j], 0, a.c_f_m[j] * (1 + 1e-9)) &&
                    std::isfinite(a.csub_f_m[j]), "Invalid modal energies");
            const double ratio = a.l_h_m[j] / a.c_f_m[j];
            const double product = a.l_h_m[j] * a.c_f_m[j];
            require(ratio > 0 && std::isfinite(ratio) && product > 0 && std::isfinite(product),
                    "Unrepresentable impedance or flight time");
        }
        if (m.modes == 1)
            require(a.l_h_m[1] == 0 && a.c_f_m[1] == 0 && a.csub_f_m[1] == 0,
                    "Nonzero inactive mode");
    }
}

struct Material {
    double anchor = 0, strength = 0;
    explicit Material(const Medium& m) {
        if (!m.faces) return;
        const auto a = dielectric(m, m.reference_hz);
        anchor = a.real();
        strength = -m.tan_delta / a.imag();
        if (!(1 - strength * anchor > 0))
            throw Error(PCBPHYS_SI_INVALID, "Nonpositive high-frequency permittivity");
    }
    static Complex dielectric(const Medium& m, double f) {
        return std::log(Complex(m.high_hz, f) / Complex(m.low_hz, f));
    }
    Complex delta(const Medium& m, double f) const {
        return strength * (dielectric(m, f) - anchor);
    }
};

struct Prepared {
    double length, rdc = 0, tau = 0;
    double delay[2]{}, sum[2]{}, diff[2]{};
    Complex step[2]{}, rotation[2]{};
    bool harmonic[2]{};
    Prepared(const Medium& m, const Line& a, double spacing, double last) : length(a.length_mm * 1e-3) {
        if (m.faces) {
            const double t = a.thickness_mm * 1e-3, depth = t / m.faces;
            rdc = (1 + m.return_factor) * m.rho_ohm_m / ((a.width_mm * 1e-3) * t);
            tau = mu0 * (depth * depth) / m.rho_ohm_m;
        } else {
            for (unsigned j = 0; j < m.modes; ++j) {
                const double z = std::sqrt(a.l_h_m[j] / a.c_f_m[j]) / m.reference_ohm;
                delay[j] = length * std::sqrt(a.l_h_m[j] * a.c_f_m[j]);
                sum[j] = z + 1 / z;
                diff[j] = z - 1 / z;
                harmonic[j] = spacing > 0 && 2 * pi * last * delay[j] < 2048 && sum[j] < 100;
                if (harmonic[j]) step[j] = std::polar(1.0, 2 * pi * spacing * delay[j]);
            }
        }
    }
};

struct Symmetric {
    Complex reflection, through;
};

Symmetric ideal(Prepared& a, double omega, unsigned j, std::size_t k) {
    // Only exact harmonic grids use recurrence. Re-anchor every 16 points
    // to limit accumulated phase and modulus drift.
    if (a.harmonic[j] && k % 16) a.rotation[j] *= a.step[j];
    else a.rotation[j] = std::polar(1.0, omega * a.delay[j]);
    const double s = a.rotation[j].imag();
    const Complex den(2 * a.rotation[j].real(), a.sum[j] * s);
    const double power = std::norm(den);
    const Complex half = std::isfinite(power) ? std::conj(den) / power : 1.0 / den;
    const double delta = a.diff[j] * s;
    return {{-delta * half.imag(), delta * half.real()}, 2.0 * half};
}

Complex conductor(const Prepared& a, double omega) {
    const Complex q(0, omega * a.tau);
    if (q.imag() < 1e-5) return a.rdc * (1.0 + q * (1.0 / 3 - q / 45.0));
    const auto x = std::sqrt(q);
    // For a thick conductor the correction to coth(x)=1 is below 3e-21.
    // Some C++ runtimes otherwise overflow sinh(2*Re(x)) in complex tanh.
    if (x.real() >= 24) return a.rdc * x;
    return a.rdc * (x / std::tanh(x));
}

Symmetric broadband(double length, double ref, Complex z, Complex y) {
    // exp(-g) * sinh(g)/g is entire. A local expansion handles DC, including
    // the series resistance of finite copper. No growing exponential is used.
    const auto g = std::sqrt(z * y) * length;
    const auto a = std::exp(-g);
    const auto scale = std::norm(g) < 1e-8
        ? 1.0 + g * (-1.0 + g * (2.0 / 3 + g * (-1.0 / 3 + g * (2.0 / 15))))
        : (1.0 - a * a) / (2.0 * g);
    const auto b = (length / ref) * z * scale;
    const auto d = (length * ref) * y * scale;
    const auto den = 1.0 + a * a + b + d;
    return {(b - d) / den, 2.0 * a / den};
}

void cascade(TwoPort& net, const Symmetric& next) {
    const auto den = 1.0 - net.right * next.reflection;
    if (std::norm(den) < 1e-24)
        throw Error(PCBPHYS_SI_NUMERICAL, "Near-singular scattering cascade");
    const auto inv = std::conj(den) / std::norm(den);
    net.left += net.through * net.through * next.reflection * inv;
    net.through *= next.through * inv;
    net.right = next.reflection + next.through * next.through * net.right * inv;
}

bool finite(Complex x) {
    return std::isfinite(x.real()) && std::isfinite(x.imag());
}
} // namespace

void validate_sections(const Medium& m, const Variants& sets) {
    for (const auto& group : sets) {
        validate(m, group);
        require(group.size() == sets[0].size(), "Mismatched variant counts");
        for (std::size_t i = 0; i < group.size(); ++i) {
            const auto& a = sets[0][i];
            const auto& b = group[i];
            require(a.length_mm == b.length_mm && a.width_mm == b.width_mm &&
                    a.thickness_mm == b.thickness_mm, "A numerical variant changed the geometry");
        }
    }
    (void)Material(m);
}

std::vector<Rlgc> rlgc(const Medium& m, const Line& line, const std::vector<double>& frequency) {
    validate(m, {line});
    require(!frequency.empty() && frequency.size() <= 65536, "Expected 1 to 65536 frequencies");
    const Material material(m);
    const Prepared prepared(m, line, 0, 0);
    std::vector<Rlgc> out(frequency.size());
    for (std::size_t k = 0; k < frequency.size(); ++k) {
        const double f = frequency[k];
        require(between(f, 0, 1e13), "Invalid frequency");
        const double omega = 2 * pi * f;
        const auto z = m.faces ? conductor(prepared, omega) : Complex{};
        const auto delta = m.faces ? material.delta(m, f) : Complex{};
        const double internal = omega ? z.imag() / omega : prepared.rdc * prepared.tau / 3;
        // Equal internal impedances affect only the physical diagonal.
        auto modal = [&](unsigned j) {
            return std::array<double, 4>{
                z.real(), line.l_h_m[j] + internal, -omega * delta.imag() * line.csub_f_m[j],
                line.c_f_m[j] + delta.real() * line.csub_f_m[j]};
        };
        const auto a = modal(0), b = modal(m.modes - 1);
        for (unsigned j = 0; j != 4; ++j) {
            auto& matrix = out[k][j];
            if (m.modes == 1) matrix[0] = a[j];
            else {
                matrix[0] = matrix[3] = (a[j] + b[j]) * 0.5;
                matrix[1] = matrix[2] = (a[j] - b[j]) * 0.5;
            }
            for (double value : matrix)
                if (!std::isfinite(value))
                    throw Error(PCBPHYS_SI_NUMERICAL, "Nonfinite RLGC result");
        }
    }
    return out;
}

Network network(const Medium& m, const Channel& lines, const std::vector<double>& frequency) {
    validate(m, lines);
    require(!frequency.empty() && frequency.size() <= 65536, "Expected 1 to 65536 frequencies");
    for (double hz : frequency) require(between(hz, 0, 1e12), "Invalid frequency");
    const Material material(m);
    double spacing = !m.faces && frequency.size() >= 32 && frequency[0] == 0 ? frequency[1] : 0;
    for (std::size_t k = 2; spacing > 0 && k < frequency.size(); ++k)
        if (frequency[k] != k * spacing) spacing = 0;
    std::vector<Prepared> params;
    params.reserve(lines.size());
    for (const auto& a : lines) params.emplace_back(m, a, spacing, frequency.back());
    Network result(frequency.size());
    for (std::size_t k = 0; k < frequency.size(); ++k) {
        const double omega = 2 * pi * frequency[k];
        const auto delta = m.faces ? material.delta(m, frequency[k]) : Complex{};
        for (std::size_t i = 0; i < lines.size(); ++i) {
            const auto& a = lines[i];
            auto& p = params[i];
            const auto internal = m.faces ? conductor(p, omega) : Complex{};
            for (unsigned j = 0; j < m.modes; ++j) {
                const auto part = m.faces
                    ? broadband(p.length, m.reference_ohm, internal + Complex(0, omega * a.l_h_m[j]),
                                Complex(0, omega) * (a.c_f_m[j] + a.csub_f_m[j] * delta))
                    : ideal(p, omega, j, k);
                auto& net = result[k][j];
                if (i == 0) net = {part.reflection, part.through, part.reflection};
                else cascade(net, part);
            }
        }
        for (unsigned j = 0; j < m.modes; ++j) {
            const auto& v = result[k][j];
            if (!finite(v.left) || !finite(v.through) || !finite(v.right))
                throw Error(PCBPHYS_SI_NUMERICAL, "Nonfinite scattering response");
        }
    }
    return result;
}

Complex port(const Modal& wave, unsigned modes, unsigned out, unsigned in) {
    require((modes == 1 || modes == 2) && out < 2 * modes && in < 2 * modes, "Invalid port");
    auto coeff = [&](const TwoPort& value) {
        if (out / modes != in / modes) return value.through;
        return out < modes ? value.left : value.right;
    };
    if (modes == 1) return coeff(wave[0]);
    return 0.5 * (coeff(wave[0]) + (out % 2 == in % 2 ? 1.0 : -1.0) * coeff(wave[1]));
}
} // namespace pcbphys::si
