// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "incremental.hpp"
#include "pcbphys_signal.h"
#include "../si/channel.hpp"
#include <array>

namespace pcbphys::core {
using SignalSession = Cascade<si::Line, si::Modal>;
using TimeGrid = pcbphys_time_grid;
using Victim = pcbphys_victim;
using Peaks = pcbphys_peaks;

struct Step {
    std::size_t channels{};
    std::vector<double> values;
    pcbphys_step_checks checks{};
};

si::Line project(unsigned modes, double length_mm, double width_mm,
                 double thickness_mm, double max_er, const std::vector<double>& fields);
TimeGrid time_grid(double rise_ps, double delay_ps, double window_ps = 0);
Step step(const si::Medium&, const si::Channel&, const TimeGrid&,
          const Victim* victim = nullptr, bool check_period = true,
          SignalSession* session = nullptr);
Peaks peaks(const double* traces, std::size_t channels, std::size_t samples, double incident_v);
void tdr(const double* rho, std::size_t samples, double zref, double* output);
// Valid until the next update of this session. Caller serializes access.
const si::Network& update(SignalSession&, const si::Medium&, const si::Channel&,
                           const std::vector<double>& hz);
} // namespace pcbphys::core
