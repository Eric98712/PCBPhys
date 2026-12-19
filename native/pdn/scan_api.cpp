// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys_scan.h"
#include "adaptive.hpp"

#include <memory>
#include <utility>

struct pcbphys_scan_model {
    pcbphys::PlanePair pair;
};

namespace {
using namespace pcbphys;

template<class F> int guarded(F fn) noexcept {
    try {
        fn();
        return 0;
    } catch (const ModelError& error) {
        return static_cast<int>(error.reason);
    } catch (const std::invalid_argument&) {
        return 1;
    } catch (const std::bad_alloc&) {
        return 3;
    } catch (...) {
        return 2;
    }
}

struct Snapshot {
    std::vector<double> hz, samples;
    std::vector<pcbphys_scan_summary> summaries;
};

Target target(const pcbphys_scan_probe& p) {
    if (p.knot_count) {
        if (p.knot_count > 64 || !p.knots || p.value != 0 || p.step_a != 0)
            throw std::invalid_argument("Invalid curve input");
        std::vector<TargetKnot> knots;
        for (uint32_t j = 0; j < p.knot_count; ++j)
            knots.push_back({p.knots[2 * j], p.knots[2 * j + 1]});
        return Target(std::move(knots));
    }
    if (p.knots) throw std::invalid_argument("Unexpected knot pointer");
    return p.step_a == 0 ? Target(p.value) : Target::budget(p.value, p.step_a);
}

uint32_t u32(std::size_t n) { return static_cast<uint32_t>(n); }

void store(SweepResult&& r, const PlanePair& model, pcbphys_scan_result& out) {
    auto data = std::make_unique<Snapshot>();
    data->hz = std::move(r.hz);
    data->samples.reserve(4 * r.readings.size());
    for (const auto& v : r.readings) {
        data->samples.push_back(v.real_mohm);
        data->samples.push_back(v.imag_mohm);
        data->samples.push_back(v.spatial_bound_mohm);
        data->samples.push_back(v.target_mohm);
    }
    for (const auto& p : r.probes) {
        data->summaries.push_back({
            static_cast<uint32_t>(p.decision), u32(p.peak), u32(p.worst), u32(p.ambiguous),
            p.marker ? static_cast<int32_t>(p.marker->index) : -1, p.change
        });
    }
    const auto& q = r.quality;
    out = {u32(data->hz.size()), u32(r.probes.size()), u32(q.base_points), u32(q.iterations),
           u32(model.low_k2().size()), model.nx(), model.ny(), q.max_residual,
           q.reciprocity_error_ohm, q.peak_last_change, q.adjacent_drop, q.ratio_increase,
           data->hz.data(), data->samples.data(), data->summaries.data(), data.get()};
    data.release();
}
} // namespace

extern "C" uint32_t pcbphys_pdn_scan_abi(void) { return 1; }

extern "C" int pcbphys_pdn_model_new(
    const pcbphys_scan_plane* p, const pcbphys_scan_port* ports, uint32_t n,
    double stop_hz, uint32_t modes, pcbphys_scan_model** out) {
    if (!out || *out || !p || !ports || !n || n > 16) return 1;
    return guarded([&] {
        const pcbphys::Plane plane{p->x_mm, p->y_mm, p->width_mm, p->height_mm, p->gap_mm,
                                   p->er, p->loss_tangent, p->power_copper_um, p->return_copper_um,
                                   p->rho_ohm_m};
        std::vector<pcbphys::Port> rects;
        for (uint32_t i = 0; i < n; ++i) {
            const auto& a = ports[i];
            rects.push_back({a.x_mm, a.y_mm, a.width_mm, a.height_mm});
        }
        *out = new pcbphys_scan_model{pcbphys::PlanePair(plane, rects, stop_hz, modes)};
    });
}

extern "C" void pcbphys_pdn_model_free(pcbphys_scan_model* model) { delete model; }

extern "C" int pcbphys_pdn_scan(
    const pcbphys_scan_model* model, const pcbphys_scan_shunt* branches, uint32_t n,
    const pcbphys_scan_probe* monitors, uint32_t p, double start_hz, uint32_t density,
    double tolerance, pcbphys_scan_result* out) {
    if (!out || out->storage || !model || n > 128 || (n && !branches) ||
        !monitors || !p || p > 32) return 1;
    return guarded([&] {
        std::vector<pcbphys::Shunt> shunts;
        std::vector<pcbphys::Probe> probes;
        for (uint32_t i = 0; i < n; ++i) {
            const auto& s = branches[i];
            std::optional<double> cap;
            if (s.c_nf != 0) cap = s.c_nf;
            shunts.push_back({s.port, s.r_mohm, s.l_nh, cap});
        }
        for (uint32_t j = 0; j < p; ++j) {
            const auto& monitor = monitors[j];
            probes.push_back({monitor.observe, monitor.drive, target(monitor)});
        }
        store(pcbphys::sweep(model->pair, shunts, probes, {start_hz, density, tolerance}),
              model->pair, *out);
    });
}

extern "C" void pcbphys_pdn_scan_free(pcbphys_scan_result* out) {
    if (!out) return;
    delete static_cast<Snapshot*>(out->storage);
    *out = {};
}
