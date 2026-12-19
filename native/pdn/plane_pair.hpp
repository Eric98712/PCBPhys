// SPDX-License-Identifier: GPL-3.0-only
// C++17 API for an intact, coincident rectangular power/return plane pair.
// All coordinates are absolute millimetres. Ports are finite uniform rectangles.
#pragma once

#include <complex>
#include <cstddef>
#include <optional>
#include <vector>

namespace pcbphys {

struct Plane {
    double x_mm, y_mm, width_mm, height_mm;
    double gap_mm, er, loss_tangent;
    double power_copper_um, return_copper_um, rho_ohm_m;
};

struct Port {
    double x_mm, y_mm, width_mm, height_mm;  // centre, then dimensions
};

struct Shunt {
    std::size_t port;  // zero-based index in the input port vector
    double resistance_mohm, inductance_nh;
    std::optional<double> capacitance_nf;  // nullopt for the source-off RL branch
};

enum class Limit { below, above, inconclusive };

struct PortValue {
    std::complex<double> ohm;
    double spatial_bound_ohm;
    Limit compare_mohm(double target_mohm) const;
};

class Response {
public:
    PortValue at(std::size_t frequency, std::size_t observe, std::size_t drive) const;
    double residual() const noexcept { return residual_; }

private:
    friend class PlanePair;
    std::size_t ports_ = 0;
    double residual_ = 0.0;
    std::vector<std::complex<double>> z_;
    std::vector<double> bounds_;
};

// Immutable geometry after construction. Use a fresh vector of RLC assumptions
// per evaluation. Duplicate or unordered frequencies are allowed, up to 4096.
// Invalid input throws std::invalid_argument. Unresolved field/network checks
// throw std::runtime_error. Never treat an exception as an electrical failure.
class PlanePair {
public:
    PlanePair(Plane plane, const std::vector<Port>& ports, double stop_hz,
              unsigned max_mode = 384);
    Response evaluate(const std::vector<double>& frequencies_hz,
                      const std::vector<Shunt>& shunts = {}) const;

private:
    Plane plane_;
    std::size_t ports_;
    double stop_hz_, area_, cutoff_, first_omitted_;
    std::vector<double> low_k2_, weights_, moments_, diagonal_, omitted_;
};

} // namespace pcbphys
