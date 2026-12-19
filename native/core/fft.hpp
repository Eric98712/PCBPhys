// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <complex>
#include <cstddef>
#include <vector>

namespace pcbphys::core {
class InversePlan {
    std::vector<std::complex<double>> root;
public:
    explicit InversePlan(std::size_t n);
    std::vector<double> irfft(const std::vector<std::complex<double>>& positive) const;
};

// 1/n normalized real inverse DFT. positive starts at DC, omitted upper
// frequencies are zero. Supports grids with prime factors 2, 3 and 5.
std::vector<double> irfft(const std::vector<std::complex<double>>& positive,
                          std::size_t n);
}
