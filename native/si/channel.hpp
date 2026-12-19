// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "pcbphys_si.h"
#include <array>
#include <complex>
#include <stdexcept>
#include <vector>

namespace pcbphys::si {
using Line = pcbphys_si_line;
using Medium = pcbphys_si_medium;
using Drive = pcbphys_si_drive;
using Plan = pcbphys_si_plan;
using Section = pcbphys_si_section;
using Result = pcbphys_si_result;
using Complex = std::complex<double>;
using Channel = std::vector<Line>;
using Variants = std::array<Channel, 3>;

struct Error : std::runtime_error {
    int code;
    Error(int status, const char* message) : std::runtime_error(message), code(status) {}
};

struct TwoPort {
    Complex left, through, right;
};
using Modal = std::array<TwoPort, 2>;
using Network = std::vector<Modal>;
// Physical conductor basis. Each matrix is row-major, with m*m values
// for m active conductors. Frequencies include the removable f=0 limit.
using Rlgc = std::array<std::array<double, 4>, 4>;
std::vector<Rlgc> rlgc(const Medium&, const Line&, const std::vector<double>& frequency_hz);
struct Eye {
    Plan plan;
    Result result;
    std::vector<Section> sections;
    std::vector<double> period_v;
};

// Exp(+j omega t), reciprocal waves. Modal order is single or even, odd.
// The unused second mode of a single line is zero.
Network network(const Medium&, const Channel&, const std::vector<double>& frequency_hz);
Complex port(const Modal&, unsigned modes, unsigned out, unsigned in);
// Check the material, every modal input and the common physical dimensions.
void validate_sections(const Medium&, const Variants&);
Plan plan(const Drive&);
// Caller supplies verified quasi-TEM sections. Geometry gates, model
// applicability and design limits are the responsibility of the caller.
Eye eye(const Medium&, const Variants&, const Drive&);
} // namespace pcbphys::si
