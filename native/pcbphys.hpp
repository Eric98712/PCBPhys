// SPDX-License-Identifier: GPL-3.0-only
// C++17 API. Link the pcbphys static target, using the same C++ toolchain.
// For a shared library or cross-toolchain callers use pcbphys_core.h.
#pragma once
#include "pcbphys_core.h"
#include "core/coupling.hpp"
#include "core/sampling.hpp"
#include "core/signal.hpp"
#include "pdn/adaptive.hpp"
#include <memory>
#include <string>

namespace pcbphys {
class KernelError : public std::runtime_error {
public:
    int code;
    KernelError(int status, const std::string& message) : std::runtime_error(message), code(status) {}
};

namespace detail {
inline void check(int status, const char* family, const char* detail = "") {
    if (status) throw KernelError(status, std::string(family) + " status " +
                                 std::to_string(status) + (detail[0] ? ": " : "") + detail);
}
} // namespace detail

// The caller supplies trusted LP64 routines that outlive this object.
// Equal-width single/pair sections can be projected directly into SI lines.
class FieldSolver {
    std::unique_ptr<pcbphys_field_cache, decltype(&pcbphys_field_cache_destroy)>
        cache_{nullptr, pcbphys_field_cache_destroy};
public:
    explicit FieldSolver(const pcbphys_field_lapack& lapack, std::uint64_t bytes = 32u << 20) {
        pcbphys_field_cache* p = nullptr;
        detail::check(pcbphys_field_cache_create(&lapack, bytes, &p), "field cache");
        cache_.reset(p);
    }
    pcbphys_field_result solve(const pcbphys_field_spec& spec) const {
        pcbphys_field_result r{};
        detail::check(pcbphys_field_solve_cached(&spec, cache_.get(), &r), "field");
        return r;
    }
    si::Line line(const pcbphys_field_spec& spec, double length_mm, double max_er) const {
        if (spec.kind != PCBPHYS_FIELD_SYMMETRIC)
            throw std::invalid_argument("A modal line needs a symmetric section");
        const auto r = solve(spec);
        std::vector<double> c;
        for (auto a : {r.c0, r.c, r.csub}) c.insert(c.end(), a, a + r.strips * r.strips);
        return core::project(r.strips, length_mm, spec.width_a_mm, spec.copper_mm, max_er, c);
    }
    void clear() { detail::check(pcbphys_field_cache_clear(cache_.get()), "field cache"); }
    pcbphys_field_cache_stats stats() const {
        pcbphys_field_cache_stats r{};
        detail::check(pcbphys_field_cache_info(cache_.get(), &r), "field cache");
        return r;
    }
};

// A fresh snapshot owns its arrays. No pointers into those arrays are
// stored in the result, so a move/copy cannot invalidate diagnostics.
struct DcSolution {
    std::vector<double> voltage, z, h, branch, kelvin, layer_loss, interface_loss, wall_loss;
    std::vector<std::int32_t> component;
    std::size_t components, driven, unknowns, matrix_nnz, refinements;
    double initial_residual, max_kcl, power_mismatch, reciprocity_mismatch;
    double min_eigenvalue, min_resistance;
    bool passed;
};

inline DcSolution solve_dc(const pcbphys_dc_input& job) {
    const auto p = job.drives;
    if (!p || p > 128 || !job.dofs || job.links > 8000000 || (job.links && !job.link))
        throw std::invalid_argument("Invalid DC dimensions");
    DcSolution r{};
    pcbphys_dc_output out{};
    auto buffer = [](std::vector<double>& a, std::size_t groups, std::size_t width) {
        if (groups > 32000000 / width) throw std::length_error("Oversized DC result");
        a.resize(groups * width);
        return pcbphys_dc_buffer{a.data(), a.size()};
    };
    std::size_t walls = 0;
    for (std::size_t i = 0; i < job.links; ++i) walls += job.link[i].wall != nullptr;
    out.voltage = buffer(r.voltage, job.dofs, p);
    out.z = buffer(r.z, p, p);
    out.h = buffer(r.h, job.observations, p);
    out.branch = buffer(r.branch, job.links, p);
    out.kelvin = buffer(r.kelvin, job.observations, p);
    out.layer_loss = buffer(r.layer_loss, job.layers, p*p);
    out.interface_loss = buffer(r.interface_loss, job.interfaces, p*p);
    out.wall_loss = buffer(r.wall_loss, walls, p*p);
    r.component.resize(job.dofs);
    out.component = r.component.data();
    out.component_count = job.dofs;
    detail::check(pcbphys_dc_solve(&job, &out), "DC");
    r.components = out.components; r.driven = out.driven;
    r.unknowns = out.unknowns; r.matrix_nnz = out.matrix_nnz; r.refinements = out.refinements;
    r.initial_residual = out.initial_residual; r.max_kcl = out.max_kcl;
    r.power_mismatch = out.power_mismatch; r.reciprocity_mismatch = out.reciprocity_mismatch;
    r.min_eigenvalue = out.min_eigenvalue; r.min_resistance = out.min_resistance;
    r.passed = out.passed != 0;
    return r;
}

namespace loads {
struct RcScan {
    pcbphys_loads_scan summary{};
    std::vector<double> curve_ri;
};
inline RcScan scan_rc(const pcbphys_loads_network& net, double resistance_ohm,
                      double low_pf, double high_pf) {
    if (!net.count || net.count > 65536) throw std::invalid_argument("Invalid RC grid");
    RcScan r;
    r.curve_ri.resize(6 * net.count);
    char detail_text[256]{};
    detail::check(pcbphys_loads_rc(&net, resistance_ohm, low_pf, high_pf, r.curve_ri.data(),
                   r.curve_ri.size(), &r.summary, detail_text, sizeof detail_text), "RC", detail_text);
    return r;
}
inline pcbphys_loads_scan scan_disk(const pcbphys_loads_network& net, double radius) {
    pcbphys_loads_scan r{};
    char message[256]{};
    detail::check(pcbphys_loads_disk(&net, radius, &r, message, sizeof message), "disk", message);
    return r;
}
struct TransientRange {
    pcbphys_loads_range summary{};
    std::vector<pcbphys_loads_sample> samples;
    std::vector<pcbphys_loads_interval> intervals;
};
inline TransientRange caprange(const pcbphys_loads_transient& t) {
    if (!t.max_intervals || t.max_intervals > 4096) throw std::invalid_argument("Invalid range budget");
    TransientRange r;
    r.samples.resize(t.max_intervals + 1);
    r.intervals.resize(t.max_intervals);
    char message[256]{};
    detail::check(pcbphys_loads_caprange(&t, r.samples.data(), r.samples.size(),
                  r.intervals.data(), r.intervals.size(), &r.summary, message, sizeof message),
                  "capacitance range", message);
    r.samples.resize(r.summary.intervals + 1);
    r.intervals.resize(r.summary.intervals);
    return r;
}
} // namespace loads

// Factorizations own all their data. Callers keep no pointers into input arrays.
class ThermalModel {
    std::unique_ptr<pcbphys_thermal_model, decltype(&pcbphys_thermal_destroy)>
        model_{nullptr, pcbphys_thermal_destroy};
    std::size_t nodes_;
public:
    ThermalModel(const std::vector<int64_t>& a, const std::vector<int64_t>& b,
                 const std::vector<double>& conductance, const std::vector<double>& sink)
        : nodes_(sink.size()) {
        if (a.size() != b.size() || a.size() != conductance.size())
            throw std::invalid_argument("Unequal edge counts");
        pcbphys_thermal_model* p = nullptr;
        detail::check(pcbphys_thermal_create(nodes_, a.size(), a.data(), b.data(),
                      conductance.data(), sink.data(), &p), "thermal network");
        model_.reset(p);
    }
    std::vector<double> rise(const std::vector<double>& power) const {
        if (!model_ || power.size() % nodes_ || power.size() > 4194304)
            throw std::invalid_argument("Invalid thermal load cases");
        std::vector<double> values(power.size());
        detail::check(pcbphys_thermal_solve(model_.get(), power.size()/nodes_, power.data(),
                      power.size(), values.data(), values.size()), "thermal solve");
        return values;
    }
};

class PolygonPlane {
    std::unique_ptr<pcbphys_planes_model, decltype(&pcbphys_planes_destroy)>
        model_{nullptr, pcbphys_planes_destroy};
    pcbphys_planes_info info_{};
    std::size_t ports_;
public:
    explicit PolygonPlane(const pcbphys_planes_mesh& mesh) : ports_(mesh.ports) {
        pcbphys_planes_model* p = nullptr;
        detail::check(pcbphys_planes_create(&mesh, &info_, &p), "polygon plane");
        model_.reset(p);
    }
    const pcbphys_planes_info& info() const { return info_; }
    struct Sweep {
        std::vector<double> loaded_ri, lower_order_ri;
        double residual = 0;
    };
    Sweep solve(const std::vector<double>& sheet_ri, const std::vector<double>& area_ri,
                const std::vector<double>& shunt_ri) const {
        const auto n = sheet_ri.size();
        if (!model_ || n == 0 || n > 8192 || n % 2 || area_ri.size() != n ||
            shunt_ri.size() != n * ports_) throw std::invalid_argument("Invalid plane sweep");
        Sweep r;
        r.loaded_ri.resize(n * ports_ * ports_);
        r.lower_order_ri.resize(r.loaded_ri.size());
        detail::check(pcbphys_planes_solve(model_.get(), n/2, sheet_ri.data(),
                      area_ri.data(), n, shunt_ri.data(), shunt_ri.size(),
                      r.loaded_ri.data(), r.loaded_ri.size(), r.lower_order_ri.data(),
                      r.lower_order_ri.size(), &r.residual), "polygon sweep");
        return r;
    }
};
} // namespace pcbphys
