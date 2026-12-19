// SPDX-License-Identifier: GPL-3.0-only
#pragma once

#include "pcbphys_loads.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>

namespace pcbphys::loads {
using Z = std::complex<double>;
constexpr double tau = 6.283185307179586476925286766559;
constexpr std::size_t max_grid = 32769;

inline void require(bool test, const char* reason) {
    if (!test) throw std::invalid_argument(reason);
}

inline void ensure(bool test, const char* reason) {
    if (!test) throw std::runtime_error(reason);
}

inline bool between(double x, double lo, double hi) {
    return lo <= x && x <= hi;
}

inline Z get(const double* raw, std::size_t index) {
    return {raw[2 * index], raw[2 * index + 1]};
}

inline void put(double* raw, std::size_t index, Z value) {
    raw[2 * index] = value.real();
    raw[2 * index + 1] = value.imag();
}

// All admissible inputs and ordinary intermediate values are far from
// overflow. Handle very small and very large values without squaring them.
inline double mag(Z z) {
    const double d = std::norm(z);
    if (d >= std::numeric_limits<double>::min() && std::isfinite(d))
        return std::sqrt(d);
    return std::abs(z);
}

inline bool valid(Z z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

inline double vertex(Z u, Z v) {
    const double squared = std::norm(v);
    if (squared == 0) return 0;
    return -(u.real() * v.real() + u.imag() * v.imag()) / squared;
}

inline double closest(Z u, Z v, double lo, double hi) {
    return mag(u + std::clamp(vertex(u, v), lo, hi) * v);
}

struct Failure : std::runtime_error {
    int status;
    Failure(int code, const std::string& message) : std::runtime_error(message), status(code) {}
};

template <class F>
int checked(F perform, char* detail, std::size_t capacity) noexcept {
    auto message = [&](int code, const char* reason) {
        if (detail && capacity) {
            const auto size = std::min(capacity - 1, std::strlen(reason));
            std::memcpy(detail, reason, size);
            detail[size] = 0;
        }
        return code;
    };
    try {
        perform();
        return message(PCBPHYS_LOADS_OK, "");
    } catch (const Failure& e) {
        return message(e.status, e.what());
    } catch (const std::invalid_argument& e) {
        return message(PCBPHYS_LOADS_INVALID, e.what());
    } catch (const std::bad_alloc&) {
        return message(PCBPHYS_LOADS_RESOURCE, "Insufficient memory for load scan");
    } catch (const std::exception& e) {
        return message(PCBPHYS_LOADS_NUMERICAL, e.what());
    } catch (...) {
        return message(PCBPHYS_LOADS_NUMERICAL, "Unexpected load scan failure");
    }
}
}  // namespace pcbphys::loads
