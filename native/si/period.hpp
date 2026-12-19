// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "channel.hpp"

namespace pcbphys::si::detail {
// Unnormalised inverse Fourier series. The omitted high harmonics are zero.
std::vector<double> period(const std::vector<Complex>& positive, unsigned samples_per_ui);
} // namespace pcbphys::si::detail
