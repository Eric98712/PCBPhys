// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "incremental.hpp"
#include "pcbphys_coupling.h"
#include <array>
#include <complex>

namespace pcbphys::core {
using Pair = pcbphys_pair_modes;
using Pairs = std::vector<Pair>;
using Matrix4 = std::array<std::complex<double>, 16>;
using FourPorts = std::vector<Matrix4>;
using CouplingSession = Cascade<Pair, Matrix4>;

Pair modes(const std::array<double,4>& ind, const std::array<double,4>& cap,
           double first_mm, double second_mm, double zref, double max_er,
           bool paired, bool diagonal = false);
FourPorts scatter(const Pairs&, const std::vector<double>& hz);
const FourPorts& update(CouplingSession&, const Pairs&, const std::vector<double>& hz);

struct Attribution {
    std::vector<std::array<std::complex<double>, 2>> terms; // section, sample
    double residual{}, boundary{};
};
Attribution decompose(const Pairs&, const Pairs& diagonal, const std::vector<double>& hz,
                      const FourPorts&, const std::vector<unsigned>& ports);
} // namespace pcbphys::core
