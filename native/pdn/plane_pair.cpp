// SPDX-License-Identifier: GPL-3.0-only
#include "plane_pair.hpp"
#include "pcbphys_pdn.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pcbphys {
namespace {
using Z = std::complex<double>;
constexpr double pi = 3.14159265358979323846;
constexpr double mu0 = 1.25663706127e-6;
constexpr double epsilon0 = 8.8541878188e-12;
constexpr unsigned order = 5;
constexpr std::size_t max_ports = 16;
using Row = std::array<double, max_ports>;

double square(double x) { return x * x; }

void require(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

bool between(double value, double low, double high) {
    return value >= low && value <= high;
}

// Loop series impedance per square and dielectric admittance per square metre.
std::pair<Z, Z> material(const Plane& p, double hz) {
    const double w = 2 * pi * hz;
    const double h = p.gap_mm * 1e-3;
    const Z gamma = std::sqrt(Z(0, w * mu0 / p.rho_ohm_m));
    Z z(0, w * mu0 * h);
    for (double t : {p.power_copper_um, p.return_copper_um})
        z += p.rho_ohm_m * gamma / std::tanh(gamma * (1e-6 * t));
    return {z, w * Z(p.loss_tangent, 1) * (epsilon0 * p.er / h)};
}

std::vector<Row> axis(const std::vector<Port>& ports, bool x, double origin,
                      double span, unsigned last) {
    std::vector<Row> result(last + 1);
    for (std::size_t i = 0; i < ports.size(); ++i) {
        const auto& p = ports[i];
        const double centre = (x ? p.x_mm : p.y_mm) - origin;
        const double radius = (x ? p.width_mm : p.height_mm) / 2;
        result[0][i] = 1;
        for (unsigned k = 1; k <= last; ++k) {
            const double phase = pi * k / span;
            const double u = radius * phase;
            result[k][i] = std::sqrt(2.0) * std::cos(centre * phase) * std::sin(u) / u;
        }
    }
    return result;
}

double energy(const std::vector<Row>& axis_values, std::size_t i) {
    double sum = 0;
    for (const auto& v : axis_values) sum += square(v[i]);
    return sum;
}

void verify_matrix(const Z* z, const double* bounds, std::size_t n) {
    double max_z = 0;
    for (std::size_t i = 0; i < n * n; ++i) {
        const double magnitude = std::abs(z[i]);
        // Infinity is a valid indication that the spatial bound is unresolved.
        if (!std::isfinite(magnitude) || !(bounds[i] >= 0))
            throw std::runtime_error("Invalid impedance or spatial error estimate");
        max_z = std::max(max_z, magnitude);
    }
    // Cholesky of the Hermitian dissipative part plus the same tolerance
    // used by the Python eigenvalue check. No external BLAS is required.
    const double tol = 1e-11 + 1e-9 * max_z;
    Z l[max_ports][max_ports] = {};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const Z a = z[i * n + j], b = z[j * n + i];
            if (std::abs(a - b) > tol) throw std::runtime_error("Nonreciprocal solution");
            Z h = 0.5 * (a + std::conj(b));
            for (std::size_t k = 0; k < j; ++k) h -= l[i][k] * std::conj(l[j][k]);
            if (i == j) {
                if (!(h.real() + tol > 0)) throw std::runtime_error("Dissipation check failed");
                l[i][i] = std::sqrt(h.real() + tol);
            } else {
                l[i][j] = h / l[j][j];
            }
        }
    }
}
} // namespace

PlanePair::PlanePair(Plane p, const std::vector<Port>& ports, double stop_hz, unsigned last)
    : plane_(p), ports_(ports.size()), stop_hz_(stop_hz) {
    require(ports_ > 0 && ports_ <= max_ports, "Expected 1 to 16 finite ports");
    require(between(stop_hz, 1, 1e10) && last >= 16 && last <= 1536, "Invalid frequency or mode budget");
    require(between(p.x_mm, -1e5, 1e5) && between(p.y_mm, -1e5, 1e5)
            && between(p.width_mm, 0.005, 1500) && between(p.height_mm, 0.005, 1500)
            && between(p.gap_mm, 0.005, 5) && between(p.er, 1, 30)
            && between(p.loss_tangent, 0, 0.2) && between(p.rho_ohm_m, 1e-10, 1e-5)
            && between(p.power_copper_um, 1, 1000) && between(p.return_copper_um, 1, 1000),
            "Invalid plane geometry or material");
    require(std::min(p.width_mm, p.height_mm) >= 20 * p.gap_mm, "Plane pair is not thin");
    for (std::size_t i = 0; i < ports_; ++i) {
        const auto& a = ports[i];
        const double x = a.x_mm - p.x_mm, y = a.y_mm - p.y_mm;
        require(between(a.x_mm, -1e5, 1e5) && between(a.y_mm, -1e5, 1e5)
                && between(a.width_mm, p.gap_mm, 1500) && between(a.height_mm, p.gap_mm, 1500)
                && std::min(x, p.width_mm - x) >= a.width_mm / 2 - 1e-10
                && std::min(y, p.height_mm - y) >= a.height_mm / 2 - 1e-10,
                "Invalid port size or position");
        for (std::size_t j = 0; j < i; ++j) {
            const auto& b = ports[j];
            require(std::abs(a.x_mm - b.x_mm) >= (a.width_mm + b.width_mm) / 2 - 1e-10
                    || std::abs(a.y_mm - b.y_mm) >= (a.height_mm + b.height_mm) / 2 - 1e-10,
                    "Port areas overlap");
        }
    }
    const auto [z, y] = material(p, stop_hz_);
    const double wave2 = std::abs(z * y);
    require(std::sqrt(wave2) * p.gap_mm * 1e-3 <= 0.3, "Gap is electrically thick");
    const double a = p.width_mm * 1e-3, b = p.height_mm * 1e-3, span = std::max(a, b);
    area_ = a * b;
    const unsigned nx = static_cast<unsigned>(std::ceil(last * (a / span)));
    const unsigned ny = static_cast<unsigned>(std::ceil(last * (b / span)));
    cutoff_ = std::exp2(std::ceil(std::log2(std::max(32 * wave2, square(pi / span)))));
    first_omitted_ = std::min(square((nx + 1) * pi / a), square((ny + 1) * pi / b));
    require(cutoff_ < first_omitted_, "Insufficient spatial mode budget");
    const auto ax = axis(ports, true, p.x_mm, p.width_mm, nx);
    const auto ay = axis(ports, false, p.y_mm, p.height_mm, ny);
    const std::size_t pairs = ports_ * (ports_ + 1) / 2;
    moments_.assign(order * pairs, 0);
    for (unsigned m = 0; m <= nx; ++m) {
        for (unsigned n = 0; n <= ny; ++n) {
            if (m == 0 && n == 0) continue; // uniform mode is a current balance equation
            const double k2 = square(pi * m / a) + square(pi * n / b);
            const bool low = k2 <= cutoff_;
            if (low) {
                require(low_k2_.size() < 2048, "Reduce the plane size or frequency range");
                low_k2_.push_back(k2);
            }
            Row v{};
            for (std::size_t i = 0; i < ports_; ++i) v[i] = ax[m][i] * ay[n][i];
            std::size_t pair = 0;
            for (std::size_t i = 0; i < ports_; ++i) {
                for (std::size_t j = i; j < ports_; ++j, ++pair) {
                    const double w = v[i] * v[j] / area_;
                    if (low) {
                        weights_.push_back(w);
                    } else {
                        double value = w / k2;
                        for (unsigned r = 0; r < order; ++r) {
                            moments_[r * pairs + pair] += value;
                            value *= cutoff_ / k2;
                        }
                    }
                }
            }
        }
    }
    std::size_t diag = 0;
    for (std::size_t i = 0; i < ports_; ++i) {
        const auto& port = ports[i];
        const double total = 1e6 / (port.width_mm * port.height_mm);
        const double included = energy(ax, i) * energy(ay, i) / area_;
        omitted_.push_back(std::max(0.0, total - included) + total * 1e-13);
        diagonal_.push_back(moments_[diag]);
        diag += ports_ - i;
    }
}

Response PlanePair::evaluate(const std::vector<double>& frequencies,
                             const std::vector<Shunt>& shunts) const {
    const std::size_t f = frequencies.size(), p = ports_;
    require(f > 0 && f <= 4096 && shunts.size() <= 128, "Invalid frequency or branch count");
    require(omitted_.size() == p, "Missing plane basis");
    for (const auto& s : shunts) {
        require(s.port < p && between(s.resistance_mohm, 1e-4, 1e9)
                && between(s.inductance_nh, 0, 1e6)
                && (!s.capacitance_nf || between(*s.capacitance_nf, 1e-6, 1e10)), "Invalid shunt");
    }
    std::vector<Z> sheet(f), area_y(f), load(f * p);
    for (std::size_t i = 0; i < f; ++i) {
        require(between(frequencies[i], 1, stop_hz_), "Frequency outside the declared band");
        const auto [z, y] = material(plane_, frequencies[i]);
        sheet[i] = z;
        area_y[i] = y;
        const Z jw(0, 2 * pi * frequencies[i]);
        for (const auto& s : shunts) {
            Z branch = s.resistance_mohm * 1e-3 + jw * (s.inductance_nh * 1e-9);
            if (s.capacitance_nf) branch += 1.0 / (jw * (*s.capacitance_nf * 1e-9));
            load[i * p + s.port] += 1.0 / branch;
        }
    }
    const pcbphys_pdn_basis basis{
        static_cast<uint32_t>(p), static_cast<uint32_t>(low_k2_.size()), order,
        area_, cutoff_, first_omitted_, low_k2_.data(), weights_.data(),
        moments_.data(), diagonal_.data(), omitted_.data()
    };
    Response out;
    out.ports_ = p;
    out.z_.resize(f * p * p);
    out.bounds_.resize(out.z_.size());
    // std::complex<double> supports interleaved array access in C++17.
    const auto raw = [](std::vector<Z>& v) { return reinterpret_cast<double*>(v.data()); };
    if (pcbphys_pdn_abi() != 2 || pcbphys_pdn_block(
            &basis, static_cast<uint32_t>(f), raw(sheet), raw(area_y), raw(load),
            raw(out.z_), out.bounds_.data(), &out.residual_) || !(out.residual_ <= 1e-9))
        throw std::runtime_error("PDN solver or residual check failed");
    for (std::size_t i = 0; i < f; ++i)
        verify_matrix(out.z_.data() + i * p * p, out.bounds_.data() + i * p * p, p);
    return out;
}

PortValue Response::at(std::size_t k, std::size_t observe, std::size_t drive) const {
    if (observe >= ports_ || drive >= ports_ || k >= z_.size() / (ports_ * ports_))
        throw std::out_of_range("Invalid frequency, observation or drive index");
    const auto index = (k * ports_ + observe) * ports_ + drive;
    return {z_[index], bounds_[index]};
}

Limit PortValue::compare_mohm(double target) const {
    require(between(target, 1e-6, 1e10), "Invalid target impedance");
    const double value = 1000 * std::abs(ohm);
    const double radius = 1000 * spatial_bound_ohm + 1e-8 + 1e-9 * std::max(value, target);
    if (value - radius > target) return Limit::above;
    if (value + radius < target) return Limit::below;
    return Limit::inconclusive;
}
} // namespace pcbphys
