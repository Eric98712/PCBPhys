// SPDX-License-Identifier: GPL-3.0-only
#include "channel.hpp"
#include <algorithm>
#include <new>

namespace {
using namespace pcbphys::si;
template<class F> int call(F fn) noexcept {
    try {
        fn();
        return PCBPHYS_SI_OK;
    } catch (const Error& e) {
        return e.code;
    } catch (const std::bad_alloc&) {
        return PCBPHYS_SI_RESOURCE;
    } catch (...) {
        return PCBPHYS_SI_NUMERICAL;
    }
}
} // namespace

extern "C" {
uint32_t pcbphys_si_abi(void) { return 1; }

int pcbphys_si_make_plan(const pcbphys_si_drive* drive, pcbphys_si_plan* output) {
    if (!drive || !output) return PCBPHYS_SI_INVALID;
    return call([&] { *output = pcbphys::si::plan(*drive); });
}

int pcbphys_si_network(const pcbphys_si_medium* m, const pcbphys_si_line* lines, size_t n_lines,
                       const double* f, size_t nf, double* s, size_t count) {
    if (!m || !lines || !f || !s || m->modes < 1 || m->modes > 2 || n_lines < 1 || n_lines > 128 ||
        nf < 1 || nf > 65536 || count != 8 * m->modes * m->modes * nf)
        return PCBPHYS_SI_INVALID;
    return call([&] {
        const auto net = pcbphys::si::network(*m, {lines, lines + n_lines}, {f, f + nf});
        for (const auto& wave : net)
            for (unsigned i = 0; i < 2 * m->modes; ++i)
                for (unsigned j = 0; j < 2 * m->modes; ++j) {
                    const auto z = pcbphys::si::port(wave, m->modes, i, j);
                    *s++ = z.real();
                    *s++ = z.imag();
                }
    });
}

int pcbphys_si_eye(const pcbphys_si_medium* m, const pcbphys_si_line* lines, size_t n_lines,
                   const pcbphys_si_drive* drive, pcbphys_si_result* result,
                   pcbphys_si_section* sections, size_t n, double* period, size_t count) {
    if (!m || !lines || !drive || !result || !sections || !period || n < 1 || n > 128 ||
        n_lines != 3 * n) return PCBPHYS_SI_INVALID;
    return call([&] {
        if (count != 127 * pcbphys::si::plan(*drive).samples_per_ui)
            throw pcbphys::si::Error(PCBPHYS_SI_INVALID, "Incorrect PRBS sample count");
        pcbphys::si::Variants variants;
        for (size_t i = 0; i < 3; ++i)
            variants[i].assign(lines + i * n, lines + (i + 1) * n);
        const auto eye = pcbphys::si::eye(*m, variants, *drive);
        *result = eye.result;
        std::copy(eye.sections.begin(), eye.sections.end(), sections);
        std::copy(eye.period_v.begin(), eye.period_v.end(), period);
    });
}
}
