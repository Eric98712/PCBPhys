// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "pcbphys_signal.h"
#include <cstddef>

namespace pcbphys::core {
using WindowResult = pcbphys_window_result;

// Interpolate a closed window against the original time base. Inputs are in ps
// and V / incident V. Apply scale to the traces, not to the already scaled
// period-change estimate. The time knots must be strictly increasing.
WindowResult sample(const double* t, const double* wave, const double* mesh,
                    const double* extent, std::size_t count, double period_v,
                    double start_ps, double stop_ps, double scale = 1.0);
}
