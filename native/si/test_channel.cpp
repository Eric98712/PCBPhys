// SPDX-License-Identifier: GPL-3.0-only
#include "channel.hpp"
#include "period.hpp"
#include <cmath>
#include <iostream>
#include <limits>

namespace {
using namespace pcbphys::si;
constexpr double pi = 3.14159265358979323846;

void check(bool valid, const char* note) {
    if (!valid) throw std::runtime_error(note);
}

void analytic() {
    Medium m{50, 0, 0, 0, 0, 0, 0, 1, 0};
    // 75 ohms, 250 ps. A quarter wave transforms 50 ohms to 112.5 ohms.
    Line a{50, 0.4, 0.035, {3.75e-7}, {5e-9 / 75}, {5e-11}};
    const auto v = network(m, {a}, {0, 1e9, 2e9});
    check(v[0][0].left == Complex{} && v[0][0].through == Complex(1, 0), "ideal DC");
    check(std::abs(v[1][0].left - 5.0 / 13) < 1e-14, "quarter-wave reflection");
    check(std::abs(v[1][0].through - Complex(0, -12.0 / 13)) < 1e-14, "quarter-wave through");
    check(std::abs(v[2][0].through + 1.0) < 1e-14, "half-wave through");
    const Medium conductor{50, 1.724e-8, 0.5, 0.015, 1e9, 1e5, 1e12, 1, 1};
    const auto dc = network(conductor, {a, a}, {0, 1e-6})[0][0];
    const double r = 1.5 * 1.724e-8 * 0.1 / (0.0004 * 0.000035);
    check(std::abs(dc.left - r / (100 + r)) < 1e-14, "series Rdc");
    check(std::abs(dc.through - 100 / (100 + r)) < 1e-14, "loaded DC");
    m.modes = 2;
    a.l_h_m[1] = 2.5e-7;
    a.c_f_m[1] = 1e-10;
    a.csub_f_m[1] = 8e-11;
    const auto pair = network(m, {a}, {1e9})[0];
    check(std::abs(port(pair, 2, 1, 0) - 2.5 / 13) < 1e-14, "NEXT");
    check(std::abs(port(pair, 2, 3, 0) - Complex(0, 0.5 / 13)) < 1e-14, "FEXT");
    check(std::abs(port(pair, 2, 2, 0) - port(pair, 2, 3, 0) - Complex(0, -1)) < 1e-14,
          "differential drive");
}

void series() {
    // Exercise the smallest spectrum, Nyquist of each radix stage, negative
    // frequencies folding to q=-9, and the final sample of a 127-bit period.
    for (unsigned n = 64; n <= 4096; n *= 2) {
        const unsigned length = n * 127;
        for (unsigned last : {0u, 1u, n / 2, n, 22 * length / 320}) {
            std::vector<Complex> c(last + 1);
            c[0] = 0.03125;
            for (unsigned k : {1u, 3u, n / 2, n - 1, n, n + 2, last})
                if (k && k <= last) c[k] = Complex(0.03 * std::cos(k), 0.04 * std::sin(k));
            const auto period = detail::period(c, n);
            check(period.size() == length, "period length");
            for (unsigned i : {0u, 3u, 126u, 127u, n, length / 2, length - 1}) {
                double exact = c[0].real();
                for (unsigned k = 1; k <= last; ++k) {
                    if (c[k] == Complex{}) continue;
                    const auto index = (static_cast<uint64_t>(i) * k) % length;
                    exact += 2 * (c[k] * std::polar(1.0, 2 * pi * index / length)).real();
                }
                check(std::abs(exact - period[i]) < 1e-13, "direct inverse Fourier series");
            }
        }
    }
}
} // namespace

int main() {
    try {
        analytic();
        series();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
