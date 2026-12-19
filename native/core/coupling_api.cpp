// SPDX-License-Identifier: GPL-3.0-only
#include "checked.hpp"
#include "coupling.hpp"
#include <algorithm>

using namespace pcbphys::core;
using namespace pcbphys::core::abi;

struct pcbphys_coupling_session {
    CouplingSession tree;
};

extern "C" {
pcbphys_coupling_session* pcbphys_coupling_create(void) {
    return new (std::nothrow) pcbphys_coupling_session;
}

void pcbphys_coupling_destroy(pcbphys_coupling_session* handle) { delete handle; }

int pcbphys_coupling_stats(const pcbphys_coupling_session* handle, pcbphys_reuse* out) {
    if (!handle || !out) return PCBPHYS_SI_INVALID;
    *out = counts(handle->tree.stats);
    return PCBPHYS_SI_OK;
}

int pcbphys_coupling_modes(const double* ind, const double* cap, double first, double second,
                           double zref, double er, unsigned paired, unsigned diagonal, Pair* out) {
    return invoke([&] {
        check(ind && cap && out && paired <= 1 && diagonal <= 1);
        *out = modes({ind[0],ind[1],ind[2],ind[3]}, {cap[0],cap[1],cap[2],cap[3]},
                     first, second, zref, er, paired != 0, diagonal != 0);
    });
}

int pcbphys_coupling_scatter(pcbphys_coupling_session* handle, const Pair* chain,
                             size_t size, const double* hz, size_t count, double* output,
                             size_t capacity) {
    return invoke([&] {
        check(chain && size && size <= 128 && hz && count && count <= 65536 &&
              output && capacity == count * 32);
        Pairs lines(chain, chain + size);
        std::vector<double> grid(hz, hz + count);
        FourPorts temp;
        if (!handle) temp = scatter(lines, grid);
        const auto& network = handle ? update(handle->tree, lines, grid) : temp;
        for (const auto& response : network)
            for (auto value : response) push(output, value);
    });
}

int pcbphys_coupling_decompose(const Pair* chain, const Pair* diagonal, size_t size,
                               const double* hz, size_t count, const double* spectrum,
                               size_t ns, const uint32_t* ports, double* terms,
                               size_t nt, double* checks) {
    return invoke([&] {
        check(chain && diagonal && size && size <= 128 && hz && count && count <= 65536 &&
              spectrum && ns == count * 32 && ports && terms && nt == 4*size*count &&
              size*count <= 1048576 && checks);
        FourPorts source(count);
        for (auto& matrix : source)
            for (auto& value : matrix) {
                value = {spectrum[0], spectrum[1]};
                spectrum += 2;
            }
        const auto result = decompose({chain, chain + size}, {diagonal, diagonal + size},
                                      {hz, hz + count}, source,
                                      std::vector<unsigned>(ports, ports + count));
        for (const auto& row : result.terms)
            for (const auto& value : row) push(terms, value);
        checks[0] = result.residual;
        checks[1] = result.boundary;
    });
}
}
