// SPDX-License-Identifier: GPL-3.0-only
#include "adaptive.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <utility>

namespace pcbphys {
namespace {
using Values = std::vector<double>;
constexpr double pi = 3.14159265358979323846;
constexpr double epsilon0 = 8.8541878188e-12;
constexpr double speed = 299792458.0;

void require(bool condition, const char* msg) {
    if (!condition) throw std::invalid_argument(msg);
}

bool within(double x, double lo, double hi) { return x >= lo && x <= hi; }

void unique(Values& v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

void check_count(std::size_t n, const SweepOptions& options) {
    if (n > options.max_points)
        throw ModelError(Exclusion::frequency_budget, "Split the sweep into smaller bands");
}

// Estimate antiresonances in the lossless equipotential limit. With x=w^2,
// Y/(jw) = C0 - sum(1/Lsource)/x + sum(Cj/(1-x*Lj*Cj)).
// This scalar function increases between successive branch poles. Bisection
// avoids both an eigensolver dependency and a poorly scaled dense matrix.
// Repeated poles only need one seed. All returned frequencies are subsequently
// evaluated on the lossy, spatially distributed network.
void add_uniform(Values& seeds, const Plane& plane, const std::vector<Shunt>& branches,
                 double lo, double hi) {
    using Real = long double;
    struct Leg { Real pole, cap; };
    const auto w2 = [](double hz) {
        const Real w = 2 * static_cast<Real>(pi) * hz;
        return w * w;
    };
    Real capacitance = epsilon0 * plane.er * (plane.width_mm * 1e-3) *
                       (plane.height_mm * 1e-3) / (plane.gap_mm * 1e-3);
    Real inverse_l = 0;
    std::vector<Leg> legs;
    std::vector<Real> cuts{w2(lo), w2(hi)};
    for (const auto& s : branches) {
        const Real l = s.inductance_nh * 1e-9L;
        if (!s.capacitance_nf) {
            if (l > 0) inverse_l += 1 / l;
        } else if (l == 0) {
            capacitance += *s.capacitance_nf * 1e-9L;
        } else {
            const Real c = *s.capacitance_nf * 1e-9L;
            const Real pole = 1 / (l * c);
            legs.push_back({pole, c});
            if (w2(lo) < pole && pole < w2(hi)) {
                cuts.push_back(pole);
                seeds.push_back(static_cast<double>(std::sqrt(pole) / (2 * pi)));
            }
        }
    }
    if (legs.empty() && inverse_l == 0) return;
    if (!std::isfinite(inverse_l))
        throw ModelError(Exclusion::frequency_seeds, "Source inductance is too small to resolve");
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    const auto admittance = [&](Real x, bool right_side) {
        Real y = capacitance - inverse_l / x;
        for (const Leg& leg : legs) {
            if (x == leg.pole)
                return right_side ? -std::numeric_limits<Real>::infinity()
                                  : std::numeric_limits<Real>::infinity();
            // An overflowed pole is outside the band. Its leg acts as a capacitor.
            y += std::isinf(leg.pole) ? leg.cap : leg.cap * (leg.pole / (leg.pole - x));
        }
        return y;
    };
    for (std::size_t k = 1; k < cuts.size(); ++k) {
        Real a = cuts[k - 1], b = cuts[k];
        if (!(admittance(a, true) < 0 && admittance(b, false) > 0)) continue;
        for (unsigned j = 0; j < 80; ++j) {
            const Real mid = std::sqrt(a * b);
            if (!(mid > a && mid < b)) break;
            if (admittance(mid, true) < 0) a = mid;
            else b = mid;
        }
        const double hz = static_cast<double>(std::sqrt((a + b) / 2) / (2 * pi));
        if (lo < hz && hz < hi) seeds.push_back(hz);
    }
}

Values initial(const PlanePair& model, const std::vector<Shunt>& shunts,
               const std::vector<Probe>& probes, const SweepOptions& settings) {
    const double lo = settings.start_hz, hi = model.stop_hz();
    require(lo >= 1 && hi >= lo * 1.00001, "Invalid sweep frequency interval");
    require(settings.points_per_decade >= 16 && settings.points_per_decade <= 256 &&
            within(settings.peak_rtol, 1e-6, 0.05) &&
            settings.max_points >= 1 && settings.max_points <= 24576, "Invalid sweep settings");
    const double intervals = std::log10(hi / lo) * settings.points_per_decade;
    require(intervals <= 1600, "Too many base frequency intervals");
    require(!probes.empty() && probes.size() <= 32, "Expected 1 to 32 probes");
    model.validate_shunts(shunts);
    const unsigned count = std::max(8u, static_cast<unsigned>(std::ceil(intervals)));
    Values seeds{lo, hi};
    for (unsigned i = 1; i < count; ++i)
        seeds.push_back(std::exp(std::log(lo) + std::log(hi / lo) * i / count));
    for (const auto& p : probes) {
        require(p.drive < model.ports().size() && p.observe < model.ports().size(),
                "Probe references an unknown port");
        const auto& knots = p.target.knots();
        if (!knots.empty()) {
            require(knots.front().hz <= lo && knots.back().hz >= hi, "Incomplete target coverage");
            for (const auto& k : knots) if (lo < k.hz && k.hz < hi) seeds.push_back(k.hz);
        }
    }
    for (double k2 : model.low_k2()) {
        const double hz = speed * std::sqrt(k2 / model.plane().er) / (2 * pi);
        if (lo < hz && hz < hi) seeds.push_back(hz);
    }
    add_uniform(seeds, model.plane(), shunts, lo, hi);
    for (double& f : seeds) f = std::clamp(f, lo, hi);
    unique(seeds);
    check_count(seeds.size(), settings);
    return seeds;
}

struct Peak {
    std::size_t index = 0;
    double value = 0, drop = 0;
};

struct Peaks {
    Peak magnitude, ratio;
    double shoulder() const { return std::max(magnitude.drop, ratio.drop); }
};

using PeaksByProbe = std::vector<Peaks>;

PeaksByProbe maxima(const SweepResult& s) {
    PeaksByProbe out(s.probes.size());
    for (std::size_t i = 0; i < s.hz.size(); ++i) {
        for (std::size_t j = 0; j < out.size(); ++j) {
            const auto& v = s.readings[i * out.size() + j];
            if (v.magnitude_mohm > out[j].magnitude.value) out[j].magnitude = {i, v.magnitude_mohm, 0};
            if (v.ratio() > out[j].ratio.value) out[j].ratio = {i, v.ratio(), 0};
        }
    }
    for (std::size_t j = 0; j < out.size(); ++j) {
        const auto drop = [&](Peak& top, bool ratio) {
            const auto& l = s.at(top.index > 0 ? top.index - 1 : 0, j);
            const auto& r = s.at(std::min(top.index + 1, s.hz.size() - 1), j);
            const double low = ratio ? std::min(l.ratio(), r.ratio())
                                     : std::min(l.magnitude_mohm, r.magnitude_mohm);
            top.drop = (top.value - low) / std::max(1e-300, top.value);
        };
        drop(out[j].magnitude, false);
        drop(out[j].ratio, true);
    }
    return out;
}

void between(Values& raw, double a, double b, unsigned divisions) {
    const double start = std::log(a), span = std::log(b) - start;
    for (unsigned k = 1; k < divisions; ++k)
        raw.push_back(std::clamp(std::exp(start + span * k / divisions), a, b));
}

bool peak(double a, double b, double c) {
    return b >= a && b >= c && b > std::min(a, c) * (1 + 1e-10);
}

// Sample the projected pole and both shoulders for rapid rotations. The
// affine approximation to 1/Z is never used for a threshold comparison.
Values candidates(const SweepResult& s) {
    Values raw;
    std::vector<bool> cells(s.hz.size() - 1);
    cells.front() = cells.back() = true;
    unsigned peaks = 0, rotations = 0;
    for (std::size_t i = 0; i + 1 < s.hz.size(); ++i) {
        bool found = false;
        for (std::size_t j = 0; j < s.probes.size(); ++j) {
            const auto& a = s.at(i, j);
            const auto& b = s.at(i + 1, j);
            if (!found && i > 0) {
                const auto& left = s.at(i - 1, j);
                found = peak(left.magnitude_mohm, a.magnitude_mohm, b.magnitude_mohm) ||
                        peak(left.ratio(), a.ratio(), b.ratio());
            }
            const double dot = a.real_mohm * b.real_mohm + a.imag_mohm * b.imag_mohm;
            if (!(dot < 0.5 * a.magnitude_mohm * b.magnitude_mohm &&
                  std::max(a.magnitude_mohm, b.magnitude_mohm) > 1e-12)) continue;
            if (++rotations > 2048)
                throw ModelError(Exclusion::peak_budget, "Too many rapid phase rotations");
            cells[i] = true;
            using Z = std::complex<double>;
            const Z end(b.real_mohm, b.imag_mohm);
            const Z difference = Z(a.real_mohm, a.imag_mohm) - end;
            const double fraction = std::clamp((std::norm(end) - dot) / std::norm(difference), 0.0, 1.0);
            const double width = s.hz[i + 1] - s.hz[i];
            const double center = s.hz[i] + width * fraction;
            const double side = std::max(center * 3e-12, width * std::abs(end / difference + fraction) * 0.04);
            if (!std::isfinite(center) || !std::isfinite(side))
                throw ModelError(Exclusion::frequency_seeds, "Unresolved pole projection");
            for (double x : {center, center - side, center + side})
                raw.push_back(std::clamp(x, s.hz.front(), s.hz.back()));
        }
        if (found) {
            if (++peaks > 512) throw ModelError(Exclusion::peak_budget, "Too many local peaks");
            cells[i - 1] = cells[i] = true;
        }
    }
    for (std::size_t i = 0; i < cells.size(); ++i)
        if (cells[i]) between(raw, s.hz[i], s.hz[i + 1], 5);
    return raw;
}

void refine(SweepResult& s, Values raw, const PlanePair& model,
            const std::vector<Shunt>& shunts, const std::vector<Probe>& probes,
            const SweepOptions& options) {
    if (raw.empty()) return;
    unique(raw);
    if (!s.hz.empty()) {
        // Use neighbours from the previous grid. Do not erase distinct,
        // intentionally close samples within a newly projected group.
        const auto existing = [&](double f) {
            const auto it = std::lower_bound(s.hz.begin(), s.hz.end(), f);
            return it == s.hz.begin() || it == s.hz.end() ||
                   f >= *it * (1 - 1e-12) || f <= *(it - 1) * (1 + 1e-12);
        };
        raw.erase(std::remove_if(raw.begin(), raw.end(), existing), raw.end());
    }
    if (raw.empty()) return;
    check_count(s.hz.size() + raw.size(), options);
    const std::size_t p = probes.size();
    std::vector<Reading> added;
    added.reserve(raw.size() * p);
    for (std::size_t offset = 0; offset < raw.size(); offset += 512) {
        const auto end = std::min(offset + 512, raw.size());
        const Values slice(raw.begin() + offset, raw.begin() + end);
        const auto response = model.evaluate(slice, shunts);
        s.quality.max_residual = std::max(s.quality.max_residual, response.residual());
        s.quality.reciprocity_error_ohm =
            std::max(s.quality.reciprocity_error_ohm, response.reciprocity_error_ohm());
        for (std::size_t k = 0; k < slice.size(); ++k) {
            for (const auto& probe : probes) {
                const auto v = response.at(k, probe.observe, probe.drive);
                const auto z = v.ohm * 1000.0;
                const double goal = probe.target.at(slice[k]);
                const double mag = std::abs(z);
                if (!(goal > 0) || !std::isfinite(mag / goal))
                    throw ModelError(Exclusion::network_failure, "Non-finite impedance ratio");
                added.push_back({z.real(), z.imag(), v.spatial_bound_ohm * 1000, goal, mag});
            }
        }
    }
    if (s.hz.empty()) {
        s.hz = std::move(raw);
        s.readings = std::move(added);
        return;
    }
    Values hz;
    std::vector<Reading> values;
    hz.reserve(s.hz.size() + raw.size());
    values.reserve((s.hz.size() + raw.size()) * p);
    std::size_t i = 0, j = 0;
    while (i < s.hz.size() || j < raw.size()) {
        const bool old = j == raw.size() || (i < s.hz.size() && s.hz[i] < raw[j]);
        const auto& readings = old ? s.readings : added;
        const auto k = old ? i++ : j++;
        hz.push_back(old ? s.hz[k] : raw[k]);
        const auto start = readings.begin() + k * p;
        values.insert(values.end(), start, start + p);
    }
    s.hz = std::move(hz);
    s.readings = std::move(values);
}

void summarize(SweepResult& s, const PlanePair& model, const std::vector<Probe>& probes,
               const PeaksByProbe& baseline, double tolerance) {
    const PeaksByProbe final = maxima(s);
    s.decision = Decision::pass;
    for (std::size_t j = 0; j < probes.size(); ++j) {
        auto& q = s.probes[j];
        q.peak = final[j].magnitude.index;
        q.worst = final[j].ratio.index;
        q.stable = q.change <= tolerance;
        s.quality.ratio_increase = std::max(s.quality.ratio_increase,
                                           final[j].ratio.value - baseline[j].ratio.value);
        for (std::size_t k = 0; k < s.hz.size(); ++k) {
            const auto& v = s.at(k, j);
            const Limit state = v.limit();
            if (state == Limit::inconclusive) ++q.ambiguous;
            if (v.ratio() <= 1) continue;
            if (q.bands.empty() || q.bands.back().last + 1 != k)
                q.bands.push_back({k, k, k, 0});
            auto& band = q.bands.back();
            band.last = k;
            if (s.at(band.max_ratio, j).ratio() < v.ratio()) band.max_ratio = k;
            if (state != Limit::above) continue;
            ++band.confirmed;
            if (!q.marker || s.at(q.marker->index, j).ratio() < v.ratio()) {
                q.marker = Observation{k, model.ports()[probes[j].observe],
                                       model.ports()[probes[j].drive]};
            }
        }
        if (q.marker) q.decision = s.decision = Decision::fail;
        else if (q.stable && !q.ambiguous) q.decision = Decision::pass;
        else if (s.decision != Decision::fail) s.decision = Decision::inconclusive;
    }
}
} // namespace

Target::Target(double value) : fixed_(value) {
    require(within(value, 1e-6, 1e10), "Invalid fixed target in milliohms");
}

Target::Target(std::vector<TargetKnot> curve) : knots_(std::move(curve)) {
    require(knots_.size() >= 2 && knots_.size() <= 64, "Expected 2 to 64 target knots");
    double prev = 0;
    for (const auto& k : knots_) {
        require(within(k.hz, 1, 1e10) && within(k.mohm, 1e-6, 1e10) &&
                k.hz > prev * (1 + 1e-9), "Invalid or unordered target knots");
        prev = k.hz;
    }
}

Target Target::budget(double mv, double amps) {
    require(within(mv, 1e-6, 1e6) && within(amps, 1e-6, 1e6), "Invalid noise or load step");
    Target out(1.0);
    out.fixed_ = mv / amps;
    return out;
}

double Target::at(double f) const {
    require(within(f, 1, 1e10), "Invalid target frequency");
    if (knots_.empty()) return fixed_;
    require(within(f, knots_.front().hz, knots_.back().hz), "Target extrapolation is not allowed");
    const auto b = std::lower_bound(knots_.begin(), knots_.end(), f,
        [](const TargetKnot& k, double hz) { return k.hz < hz; });
    if (b->hz == f || b == knots_.begin()) return b->mohm;
    const auto a = b - 1;
    const double t = std::log1p((f - a->hz) / a->hz) / std::log1p((b->hz - a->hz) / a->hz);
    return a->mohm * std::exp(t * std::log(b->mohm / a->mohm));
}

Limit Reading::limit() const noexcept {
    const double guard = 1e-8 + 1e-9 * std::max(magnitude_mohm, target_mohm);
    if (magnitude_mohm - spatial_bound_mohm - guard > target_mohm) return Limit::above;
    if (magnitude_mohm + spatial_bound_mohm + guard < target_mohm) return Limit::below;
    return Limit::inconclusive;
}

const Reading& SweepResult::at(std::size_t k, std::size_t j) const {
    if (k >= hz.size() || j >= probes.size()) throw std::out_of_range("Invalid sample or probe");
    return readings.at(k * probes.size() + j);
}

SweepResult sweep(const PlanePair& model, const std::vector<Shunt>& shunts,
                  const std::vector<Probe>& probes, SweepOptions options) {
    SweepResult s;
    auto seeds = initial(model, shunts, probes, options);
    s.probes.resize(probes.size());
    const auto add = [&](Values values) {
        refine(s, std::move(values), model, shunts, probes, options);
    };
    add(std::move(seeds));
    s.quality.base_points = s.hz.size();
    const auto baseline = maxima(s);
    Values raw;
    for (std::size_t i = 1; i < s.hz.size(); ++i) between(raw, s.hz[i - 1], s.hz[i], 2);
    add(std::move(raw));
    auto old = maxima(s);
    for (unsigned iteration = 1; iteration <= 8; ++iteration) {
        add(candidates(s));
        auto next = maxima(s);
        auto& q = s.quality;
        q.iterations = iteration;
        q.peak_last_change = q.adjacent_drop = 0;
        for (std::size_t j = 0; j < probes.size(); ++j) {
            const double change = old[j].magnitude.value > 0 ? std::max(
                1 - old[j].magnitude.value / std::max(next[j].magnitude.value, 1e-300),
                1 - old[j].ratio.value / std::max(next[j].ratio.value, 1e-300)) : 0;
            q.peak_last_change = std::max(q.peak_last_change, change);
            q.adjacent_drop = std::max(q.adjacent_drop, next[j].shoulder());
            s.probes[j].change = std::max(change, next[j].shoulder());
        }
        old = std::move(next);
        if (iteration >= 3 && std::max(q.peak_last_change, q.adjacent_drop) <= options.peak_rtol)
            break;
    }
    // Add real samples around the edges of nominal excess. Do not estimate
    // exact crossing frequencies from the location of the adjacent samples.
    for (unsigned k = 0; k < 4; ++k) {
        Values extra;
        for (std::size_t i = 1; i < s.hz.size(); ++i) {
            for (std::size_t j = 0; j < probes.size(); ++j) {
                if ((s.at(i, j).ratio() > 1) != (s.at(i - 1, j).ratio() > 1)) {
                    between(extra, s.hz[i - 1], s.hz[i], 2);
                    break;
                }
            }
        }
        if (extra.empty()) break;
        add(std::move(extra));
    }
    summarize(s, model, probes, baseline, options.peak_rtol);
    return s;
}
} // namespace pcbphys
