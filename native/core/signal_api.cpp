// SPDX-License-Identifier: GPL-3.0-only
#include "checked.hpp"
#include "sampling.hpp"
#include <algorithm>

using namespace pcbphys;
using namespace pcbphys::core::abi;

struct pcbphys_signal_session {
    core::SignalSession tree;
};

extern "C" {
pcbphys_signal_session* pcbphys_signal_create(void) {
    return new (std::nothrow) pcbphys_signal_session;
}

void pcbphys_signal_destroy(pcbphys_signal_session* handle) {
    delete handle;
}

int pcbphys_signal_stats(const pcbphys_signal_session* handle, pcbphys_reuse* result) {
    if (!handle || !result) return PCBPHYS_SI_INVALID;
    *result = counts(handle->tree.stats);
    return PCBPHYS_SI_OK;
}

int pcbphys_signal_project(unsigned modes, double length, double width, double thickness,
                           double er, const double* fields, size_t count, si::Line* target) {
    return invoke([&] {
        check(target && fields && (modes == 1 || modes == 2) && count == 3 * modes * modes);
        *target = core::project(modes, length, width, thickness, er, {fields, fields + count});
    });
}

int pcbphys_signal_rlgc(const si::Medium* env, const si::Line* line, const double* hz,
                        size_t n, double* out, size_t capacity) {
    return invoke([&] {
        check(env && line && hz && out && (env->modes == 1 || env->modes == 2) && n && n <= 65536);
        const auto width = env->modes * env->modes;
        check(capacity == 4 * n * width);
        const auto values = si::rlgc(*env, *line, {hz, hz + n});
        for (const auto& sample : values)
            for (const auto& matrix : sample)
                out = std::copy_n(matrix.begin(), width, out);
    });
}

int pcbphys_signal_modal(pcbphys_signal_session* handle, const si::Medium* env,
                         const si::Line* lines, size_t size, const double* hz,
                         size_t n, double* out, size_t capacity) {
    return invoke([&] {
        check(env && lines && size && size <= 128 && hz && n && n <= 65536 &&
              (env->modes == 1 || env->modes == 2) && out && capacity == 6 * n * env->modes);
        const si::Channel route(lines, lines + size);
        const std::vector<double> grid(hz, hz+n);
        si::Network tmp;
        if (!handle) tmp = si::network(*env, route, grid);
        const auto& network = handle ? core::update(handle->tree, *env, route, grid) : tmp;
        double* through = out + 2*n*env->modes;
        double* right = through + 2*n*env->modes;
        for (const auto& sample : network)
            for (unsigned j = 0; j < env->modes; ++j) {
                push(out, sample[j].left);
                push(through, sample[j].through);
                push(right, sample[j].right);
            }
    });
}

int pcbphys_signal_grid(double rise, double delay, double window, pcbphys_time_grid* out) {
    return invoke([&] {
        check(out);
        *out = core::time_grid(rise, delay, window);
    });
}

int pcbphys_signal_step(pcbphys_signal_session* handle, const si::Medium* env,
                        const si::Line* lines, size_t size, const pcbphys_time_grid* grid,
                        const pcbphys_victim* load, double* out, size_t capacity,
                        pcbphys_step_checks* checks) {
    return invoke([&] {
        check(env && lines && size && size <= 128 && grid && out &&
              (env->modes == 1 || env->modes == 2));
        const std::size_t channels = env->modes == 1 ? 2 : load ? 8 : 6;
        check(capacity == channels * grid->samples);
        const auto result = core::step(*env, {lines, lines+size}, *grid, load, checks != nullptr,
                                       handle ? &handle->tree : nullptr);
        std::copy(result.values.begin(), result.values.end(), out);
        if (checks) *checks = result.checks;
    });
}

int pcbphys_signal_peaks(const double* waves, size_t channels, size_t samples,
                         double amplitude, pcbphys_peaks* out) {
    return invoke([&] {
        check(out);
        *out = core::peaks(waves, channels, samples, amplitude);
    });
}

int pcbphys_signal_tdr(const double* rho, size_t samples, double zref, double* output) {
    return invoke([&] { core::tdr(rho, samples, zref, output); });
}

int pcbphys_signal_window(const double* time, const double* wave, const double* mesh,
                          const double* extent, size_t n, double period, double start,
                          double stop, double scale, pcbphys_window_result* out) {
    return invoke([&] {
        check(out && n <= 33025);
        *out = core::sample(time, wave, mesh, extent, n, period, start, stop, scale);
    });
}
}
