// SPDX-License-Identifier: GPL-3.0-only
#include "period.hpp"
#include <algorithm>
#include <cmath>

namespace pcbphys::si::detail {
namespace {
constexpr double two_pi = 6.28318530717958647692;
constexpr int bits = 127;
constexpr int block = 16;
constexpr int max_q = 9; // 2.2 * 127 / 32 < 9 from the rise-time sampling rule

// Process consecutive phases together. The padded lane is never emitted.
template<int count> struct Row { double re[count], im[count]; };
using Strip = Row<block>;
using Full = Row<bits + 1>;

struct Tables {
    std::vector<Full> phase;
    std::array<Full, 2 * max_q + 1> shift;
    std::vector<Complex> roots;
    std::vector<unsigned> reversed;
    explicit Tables(int n) : phase(n / 2 + 1), roots(n / 2 + 1), reversed(n / 2) {
        auto fill = [](Full& row, double step) {
            for (int b = 0; b <= bits; ++b) {
                row.re[b] = std::cos(step * b);
                row.im[b] = std::sin(step * b);
            }
        };
        for (int q = -max_q; q <= max_q; ++q) fill(shift[q + max_q], two_pi * q / bits);
        for (int r = 0; r <= n / 2; ++r) {
            fill(phase[r], two_pi * r / (bits * n));
            roots[r] = std::polar(1.0, two_pi * r / n);
        }
        for (int i = 1; i < n / 2; ++i)
            reversed[i] = (reversed[i >> 1] >> 1) | ((i & 1) * (n / 4));
    }
};

template<int N = 64> const Tables& tables(unsigned n) {
    // Only immutable rotations and indices are shared across calls.
    if (n == N) {
        static const Tables t(N);
        return t;
    }
    if constexpr (N < 4096) return tables<N * 2>(n);
    throw Error(PCBPHYS_SI_INVALID, "Unsupported sampling density");
}

void partial(Strip& dst, const Tables& t, const std::vector<Complex>& c, int n, int r, int b) {
    const int kmax = static_cast<int>(c.size()) - 1;
    const int qmin = -((kmax + r) / n);
    const int qmax = kmax < r ? -1 : (kmax - r) / n;
    Strip sum{};
    for (int q = qmin; q <= qmax; ++q) {
        const int k = r + n * q;
        const auto value = k < 0 ? std::conj(c[-k]) : c[k];
        const auto& w = t.shift[q + max_q];
        for (int j = 0; j < block; ++j) {
            sum.re[j] += value.real() * w.re[b + j] - value.imag() * w.im[b + j];
            sum.im[j] += value.real() * w.im[b + j] + value.imag() * w.re[b + j];
        }
    }
    const auto& w = t.phase[r];
    for (int j = 0; j < block; ++j) {
        dst.re[j] = sum.re[j] * w.re[b + j] - sum.im[j] * w.im[b + j];
        dst.im[j] = sum.re[j] * w.im[b + j] + sum.im[j] * w.re[b + j];
    }
}

// X[r] is Hermitian. Pack even output samples into the real part and
// odd samples into the imaginary part of a single N/2 point transform.
void pack(Strip& dst, const Strip& a, const Strip& mirror, Complex root) {
    const double x = -root.imag(), y = root.real();
    for (int j = 0; j < block; ++j) {
        const double dr = a.re[j] - mirror.re[j];
        const double di = a.im[j] + mirror.im[j];
        dst.re[j] = a.re[j] + mirror.re[j] + x * dr - y * di;
        dst.im[j] = a.im[j] - mirror.im[j] + x * di + y * dr;
    }
}

void butterfly(Strip& a, Strip& b, Complex w) {
    for (int j = 0; j < block; ++j) {
        const double x = w.real() * b.re[j] - w.imag() * b.im[j];
        const double y = w.real() * b.im[j] + w.imag() * b.re[j];
        b.re[j] = a.re[j] - x;
        b.im[j] = a.im[j] - y;
        a.re[j] += x;
        a.im[j] += y;
    }
}
} // namespace

std::vector<double> period(const std::vector<Complex>& positive, unsigned samples_per_ui) {
    const auto& t = tables(samples_per_ui);
    const int n = static_cast<int>(samples_per_ui), m = n / 2;
    if (positive.empty() || positive.size() - 1 > samples_per_ui * 22 * bits / 320)
        throw Error(PCBPHYS_SI_INVALID, "Outside the sparse PRBS harmonic budget");
    std::vector<double> y(bits * n);
    std::vector<Strip> x(m + 1), a(m);
    // For sample 127*s+b and signed harmonic k=r+q*N, first sum the few
    // occupied q terms, rotating by k*b/(127*N) cycles. What remains is
    // an ordinary N-point real inverse transform in r, with output index s.
    for (int b = 0; b < bits; b += block) {
        for (int r = 0; r <= m; ++r) partial(x[r], t, positive, n, r, b);
        for (int r = 0; r < m; ++r) pack(a[t.reversed[r]], x[r], x[m - r], t.roots[r]);
        for (int len = 2; len <= m; len *= 2)
            for (int p = 0; p < m; p += len)
                for (int j = 0; j < len / 2; ++j)
                    butterfly(a[p + j], a[p + j + len / 2], t.roots[j * (n / len)]);
        for (int s = 0; s < m; ++s) {
            const int count = std::min(block, bits - b);
            std::copy_n(a[s].re, count, y.data() + 2 * s * bits + b);
            std::copy_n(a[s].im, count, y.data() + (2 * s + 1) * bits + b);
        }
    }
    return y;
}
} // namespace pcbphys::si::detail
