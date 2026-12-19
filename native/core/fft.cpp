// SPDX-License-Identifier: GPL-3.0-only
#include "fft.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pcbphys::core {
namespace {
using C = std::complex<double>;
constexpr double two_pi = 6.283185307179586476925286766559;

// No thread-local destructors in a DLL that may be unloaded by the host.
// Reset the recurrence frequently to bound accumulated phase error.
std::vector<C> rotations(std::size_t n) {
    std::vector<C> w(n);
    const C step = std::polar(1.0, two_pi / n);
    for (std::size_t i = 0; i < n; ++i)
        w[i] = i % 16 ? w[i-1] * step : std::polar(1.0, two_pi * i / n);
    return w;
}

inline C rotate(C a) { return {-a.imag(), a.real()}; }

// Cooley-Tukey decimation in time, with one shared scratch-free output
// buffer. Index stride is relative to the real transform length.
void inverse(C* dst, const C* src, std::size_t n, std::size_t stride,
             const C* root, std::size_t unit, std::size_t occupied) {
    if (n == 1) {
        dst[0] = src[0];
        return;
    }
    // Only bins [0,occupied) and their mirror can be nonzero. Once
    // decimated by that width, a subtransform has at most two terms.
    // Use their exact DFT (DC and bin -1), including odd half-periods.
    if (stride >= occupied) {
        const C a = *src, b = src[(n-1)*stride];
        if (b == C{}) {
            std::fill_n(dst, n, a);
        } else {
            dst[0] = a + b;
            for (std::size_t k=1; k<n; ++k) dst[k] = a + b*root[(n-k)*unit];
        }
        return;
    }
    const std::size_t r = n % 4 == 0 ? 4 : n % 2 == 0 ? 2 : n % 3 == 0 ? 3 : 5;
    const std::size_t m = n / r;
    for (std::size_t j = 0; j < r; ++j)
        inverse(dst + j * m, src + j * stride, m, stride * r, root, unit * r, occupied);

    for (std::size_t k = 0; k < m; ++k) {
        C* y = dst + k;
        const auto p = k * unit;
        const C a = *y, b = y[m] * root[p];
        if (r == 2) {
            *y = a + b;
            y[m] = a - b;
            continue;
        }
        const C c = y[2*m] * root[2*p];
        if (r == 3) {
            const C even = a - 0.5 * (b + c);
            const C odd = 0.86602540378443864676 * rotate(b - c);
            *y = a + (b + c);
            y[m] = even + odd;
            y[2*m] = even - odd;
            continue;
        }
        const C d = y[3*m] * root[3*p];
        if (r == 4) {
            *y = (a + c) + (b + d);
            y[m] = (a - c) + rotate(b - d);
            y[2*m] = (a + c) - (b + d);
            y[3*m] = (a - c) - rotate(b - d);
            continue;
        }
        const C e = y[4*m] * root[4*p];
        constexpr double co1 = 0.30901699437494742410, co2 = -0.80901699437494742410;
        constexpr double si1 = 0.95105651629515357212, si2 = 0.58778525229247312917;
        const C u = b + e, v = c + d, x = rotate(b - e), z = rotate(c - d);
        const C e1 = a + co1 * u + co2 * v, e2 = a + co2 * u + co1 * v;
        const C o1 = si1 * x + si2 * z, o2 = si2 * x - si1 * z;
        *y = a + u + v;
        y[m] = e1 + o1;
        y[4*m] = e1 - o1;
        y[2*m] = e2 + o2;
        y[3*m] = e2 - o2;
    }
}
} // namespace

InversePlan::InversePlan(std::size_t n) {
    if (!n || n > 262144)
        throw std::invalid_argument("Invalid inverse transform dimensions");
    auto q = n;
    for (const auto r : {2, 3, 5})
        while (q % r == 0) q /= r;
    if (q != 1) throw std::invalid_argument("Expected a 2/3/5-smooth transform length");
    root = rotations(n);
}

std::vector<double> InversePlan::irfft(const std::vector<C>& positive) const {
    const auto n = root.size();
    if (!n || positive.empty() || positive.size() > n / 2 + 1)
        throw std::invalid_argument("Invalid positive spectrum dimensions");
    std::vector<double> out(n);
    const bool paired = n % 2 == 0;
    const auto m = paired ? n / 2 : n;
    std::vector<C> x(m), y(m);
    if (paired) {
        // Pack the even/odd time samples into one m-point complex DFT.
        // Only a few percent of the spectrum of a Gaussian edge is occupied.
        const double dc = positive.front().real();
        const double nyquist = positive.size() > m ? positive[m].real() : 0.0;
        x[0] = {dc + nyquist, dc - nyquist};
        for (std::size_t k = 1; k < std::min(m, positive.size()); ++k) {
            const C v = positive[k], z = rotate(root[k] * v);
            x[k] += v + z;
            x[m - k] += std::conj(v - z);
        }
        inverse(y.data(), x.data(), m, 1, root.data(), 2, positive.size());
        for (std::size_t i = 0; i < m; ++i) {
            out[2*i] = y[i].real() / n;
            out[2*i+1] = y[i].imag() / n;
        }
    } else {
        x[0] = positive.front().real();
        for (std::size_t k = 1; k < positive.size(); ++k) {
            x[k] = positive[k];
            x[n - k] = std::conj(positive[k]);
        }
        inverse(y.data(), x.data(), m, 1, root.data(), 1, positive.size());
        for (std::size_t i = 0; i < m; ++i) out[i] = y[i].real() / n;
    }
    return out;
}

std::vector<double> irfft(const std::vector<C>& positive, std::size_t n) {
    return InversePlan(n).irfft(positive);
}
} // namespace pcbphys::core
