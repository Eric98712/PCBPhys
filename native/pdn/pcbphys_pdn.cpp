// SPDX-License-Identifier: GPL-3.0-only
// Frequency blocks are independent. No global state or Python dependency.
#include "pcbphys_pdn.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <utility>

namespace {
using Z = std::complex<double>;
constexpr unsigned max_ports = 16;
constexpr unsigned N = max_ports + 1;
constexpr unsigned side = 2 * N - 1;
using Block = Z[N][side];

inline Z read_z(const double *data, unsigned i) {
    return {data[2 * i], data[2 * i + 1]};
}

inline Z mul(Z a, Z b) {
    return {a.real() * b.real() - a.imag() * b.imag(),
            a.real() * b.imag() + a.imag() * b.real()};
}

inline double norm1(Z v) {
    return std::abs(v.real()) + std::abs(v.imag());
}

// Pivot the augmented equations once and solve simultaneously for all
// excitation ports. The last variable is the uniform plane voltage.
bool solve_block(unsigned p, const double *spread, const double *shunt,
                 const double *common, double *result, double &residual) {
    const unsigned count = p + 1;
    const unsigned width = count + p;
    Block work;
    Block original;
    for (unsigned j = 0; j < p; ++j) {
        const Z y = read_z(shunt, j);
        for (unsigned i = 0; i < p; ++i) {
            const Z s = read_z(spread, i * p + j);
            work[i][j] = mul(s, y) + static_cast<double>(i == j);
            work[i][count + j] = s;
        }
        work[j][p] = -1;
        work[p][j] = y;
        work[p][count + j] = 1;
    }
    work[p][p] = read_z(common, 0);
    for (unsigned i = 0; i < count; ++i) {
        std::copy_n(work[i], width, original[i]);
    }
    for (unsigned k = 0; k < count; ++k) {
        unsigned pivot = k;
        for (unsigned i = k + 1; i < count; ++i) {
            if (norm1(work[i][k]) > norm1(work[pivot][k])) {
                pivot = i;
            }
        }
        if (k != pivot) {
            std::swap_ranges(work[k] + k, work[k] + width, work[pivot] + k);
        }
        if (work[k][k] == Z{}) {
            return false;
        }
        const Z inverse = 1.0 / work[k][k];
        for (unsigned j = k + 1; j < width; ++j) {
            work[k][j] = mul(work[k][j], inverse);
        }
        for (unsigned i = k + 1; i < count; ++i) {
            const Z factor = work[i][k];
            for (unsigned j = k + 1; j < width; ++j) {
                work[i][j] -= mul(factor, work[k][j]);
            }
        }
    }
    for (unsigned row = count; row > 0; --row) {
        const unsigned i = row - 1;
        for (unsigned j = count; j < width; ++j) {
            for (unsigned k = i + 1; k < count; ++k) {
                work[i][j] -= mul(work[i][k], work[k][j]);
            }
        }
    }
    double mod_a[N][N], mod_x[N][max_ports];
    for (unsigned i = 0; i < count; ++i) {
        for (unsigned j = 0; j < count; ++j) {
            mod_a[i][j] = std::sqrt(std::norm(original[i][j]));
        }
        for (unsigned j = 0; j < p; ++j) {
            const Z x = work[i][count + j];
            mod_x[i][j] = std::sqrt(std::norm(x));
            if (i < p) {
                const unsigned offset = 2 * (i * p + j);
                result[offset] = x.real();
                result[offset + 1] = x.imag();
            }
        }
    }
    for (unsigned i = 0; i < count; ++i) {
        for (unsigned j = 0; j < p; ++j) {
            const Z rhs = original[i][count + j];
            double scale = std::sqrt(std::norm(rhs));
            Z error = -rhs;
            for (unsigned k = 0; k < count; ++k) {
                scale += mod_a[i][k] * mod_x[k][j];
                error += mul(original[i][k], work[k][count + j]);
            }
            const double r = std::sqrt(std::norm(error)) / std::max(scale, 1e-30);
            if (!std::isfinite(r) || !std::isfinite(scale)) {
                return false;
            }
            residual = std::max(residual, r);
        }
    }
    return true;
}
} // namespace

extern "C" uint32_t pcbphys_pdn_abi(void) { return 2; }

extern "C" int pcbphys_pdn_terminate(
    uint32_t f, uint32_t p, const double *spread, const double *shunt,
    const double *common, double *result, double *residual) {
    if (p == 0 || p > max_ports || f == 0 || f > 4096 ||
        !spread || !shunt || !common || !result || !residual) {
        return 1;
    }
    *residual = 0;
    for (unsigned k = 0; k < f; ++k) {
        if (!solve_block(p, spread, shunt, common, result, *residual)) {
            return 2;
        }
        spread += 2 * p * p;
        shunt += 2 * p;
        common += 2;
        result += 2 * p * p;
    }
    return 0;
}

namespace {
inline double magnitude(Z value) { return std::sqrt(std::norm(value)); }

bool spatial_block(const pcbphys_pdn_basis &basis, Z sheet_z, Z area_y,
                   double *spread, double *error) {
    constexpr unsigned max_pairs = max_ports * (max_ports + 1) / 2;
    const unsigned p = basis.ports;
    const unsigned count = p * (p + 1) / 2;
    const Z a = mul(sheet_z, area_y);
    const double wave2 = magnitude(a);
    const double ratio = wave2 / basis.cutoff;
    if (!(ratio < 0.05 && wave2 < basis.first_omitted)) {
        return false;
    }
    Z coeff[max_pairs];
    const Z step = -a / basis.cutoff;
    for (unsigned i = 0; i < count; ++i) {
        coeff[i] = basis.moments[(basis.order - 1) * count + i];
    }
    double power = ratio;
    for (unsigned k = basis.order - 1; k > 0; --k) {
        for (unsigned i = 0; i < count; ++i) {
            coeff[i] = basis.moments[(k - 1) * count + i] + mul(step, coeff[i]);
        }
        power *= ratio;
    }
    for (unsigned k = 0; k < basis.low_count; ++k) {
        const Z resolvent = 1.0 / (basis.low_k2[k] + a);
        for (unsigned i = 0; i < count; ++i) {
            coeff[i] += basis.low_weights[k * count + i] * resolvent;
        }
    }
    unsigned pair = 0;
    for (unsigned i = 0; i < p; ++i) {
        for (unsigned j = i; j < p; ++j, ++pair) {
            const Z v = mul(sheet_z, coeff[pair]);
            spread[2 * (i * p + j)] = spread[2 * (j * p + i)] = v.real();
            spread[2 * (i * p + j) + 1] = spread[2 * (j * p + i) + 1] = v.imag();
        }
        const double tail = basis.omitted_energy[i] / (basis.first_omitted - wave2);
        const double series = basis.high_diagonal[i] * power / (1.0 - ratio);
        error[i] = std::sqrt(magnitude(sheet_z) * (tail + series));
    }
    return true;
}

void propagate(unsigned p, const double *result, const double *shunt,
               const double *error, double *bounds) {
    double v[max_ports];
    double denominator = 1;
    for (unsigned i = 0; i < p; ++i) {
        double sum = 0;
        for (unsigned j = 0; j < p; ++j) {
            const Z delta = static_cast<double>(i == j) -
                            mul(read_z(result, i * p + j), read_z(shunt, j));
            sum += magnitude(delta) * error[j];
        }
        v[i] = sum;
        denominator -= sum * magnitude(read_z(shunt, i)) * error[i];
    }
    for (unsigned i = 0; i < p; ++i) {
        for (unsigned j = 0; j < p; ++j) {
            bounds[i * p + j] = denominator > 0
                ? v[i] * v[j] / denominator : std::numeric_limits<double>::infinity();
        }
    }
}
} // namespace

extern "C" int pcbphys_pdn_block(
    const pcbphys_pdn_basis *basis, uint32_t f, const double *sheet_z,
    const double *area_y, const double *shunt, double *result,
    double *truncation, double *residual) {
    if (!basis || !sheet_z || !area_y || !shunt || !result || !truncation ||
        !residual || f == 0 || f > 4096 || basis->ports == 0 || basis->ports > max_ports ||
        basis->low_count > 2048 || !basis->order || basis->order > 16 ||
        !basis->moments || !basis->high_diagonal || !basis->omitted_energy ||
        (basis->low_count && (!basis->low_k2 || !basis->low_weights))) {
        return 1;
    }
    const unsigned p = basis->ports;
    double spread[2 * max_ports * max_ports];
    double error[max_ports];
    *residual = 0;
    for (unsigned k = 0; k < f; ++k) {
        const Z z = read_z(sheet_z, k), y = read_z(area_y, k);
        const double common[] = {y.real() * basis->area, y.imag() * basis->area};
        if (!spatial_block(*basis, z, y, spread, error)) {
            return 3;
        }
        if (!solve_block(p, spread, shunt, common, result, *residual)) {
            return 2;
        }
        propagate(p, result, shunt, error, truncation);
        shunt += 2 * p;
        result += 2 * p * p;
        truncation += p * p;
    }
    return 0;
}
