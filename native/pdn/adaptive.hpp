// SPDX-License-Identifier: GPL-3.0-only
// Adaptive, sampled PDN evaluation for an immutable rectangular PlanePair.
#pragma once

#include "plane_pair.hpp"

namespace pcbphys {

struct TargetKnot {
    double hz, mohm;
};

class Target {
public:
    explicit Target(double milliohm);
    explicit Target(std::vector<TargetKnot> curve);
    static Target budget(double noise_mv, double step_a);
    double at(double hz) const;
    const std::vector<TargetKnot>& knots() const noexcept { return knots_; }

private:
    double fixed_ = 0;
    std::vector<TargetKnot> knots_;
};

struct Probe {
    std::size_t observe, drive;  // zero-based indices into PlanePair::ports()
    Target target;
};

struct SweepOptions {
    double start_hz;  // stop_hz belongs to the PlanePair
    unsigned points_per_decade = 64;
    double peak_rtol = 0.005;
    std::size_t max_points = 24576;
};

enum class Decision { pass, fail, inconclusive };

struct Reading {
    double real_mohm, imag_mohm, spatial_bound_mohm, target_mohm, magnitude_mohm;
    double ratio() const noexcept { return magnitude_mohm / target_mohm; }
    Limit limit() const noexcept;
};

// Sample indices are inclusive. A run of nominal excess can contain points
// within the numerical guard, hence the separate number of confirmed points.
struct ExcessBand {
    std::size_t first, last, max_ratio, confirmed;
};

struct Observation {
    std::size_t index;  // a confirmed sample, not necessarily the nominal worst
    Port location, injection;
};

struct ProbeReport {
    Decision decision = Decision::inconclusive;
    std::size_t peak = 0, worst = 0, ambiguous = 0;
    double change = 0;
    bool stable = false;
    std::optional<Observation> marker;
    std::vector<ExcessBand> bands;
};

struct SweepQuality {
    double max_residual = 0;
    double reciprocity_error_ohm = 0;
    double peak_last_change = 0;
    double adjacent_drop = 0;
    double ratio_increase = 0;
    std::size_t base_points = 0, iterations = 0;
};

struct SweepResult {
    std::vector<double> hz;
    std::vector<Reading> readings;  // frequency-major, then probe
    std::vector<ProbeReport> probes;
    SweepQuality quality;
    Decision decision = Decision::inconclusive;
    const Reading& at(std::size_t frequency, std::size_t probe) const;
};

// Each frequency is solved with the full plane and terminations. Peak seeds
// and local interpolants only choose evaluation points. No band-wide guarantee.
// Invalid input throws std::invalid_argument. A ModelError carries the reason
// for abstention, and an ambiguous threshold is returned as inconclusive.
SweepResult sweep(const PlanePair& model, const std::vector<Shunt>& shunts,
                  const std::vector<Probe>& probes, SweepOptions options);

} // namespace pcbphys
