// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys_thermal.h"
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numeric>
#include <vector>

struct pcbphys_thermal_model {
    using Matrix = Eigen::SparseMatrix<double>;
    Matrix matrix;
    Eigen::SimplicialLDLT<Matrix> factor;
};

namespace {
int root(std::vector<int>& parent, int i) {
    while (i != parent[i]) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

int assemble(size_t n, size_t edges, const int64_t* a, const int64_t* b,
             const double* g, const double* sink, pcbphys_thermal_model& model) {
    std::vector<int> parent(n + 1);
    std::iota(parent.begin(), parent.end(), 0);
    const int ambient = static_cast<int>(n);
    std::vector<Eigen::Triplet<double>> entries;
    entries.reserve(n + 2 * edges);
    std::vector<double> diagonal(sink, sink + n);
    for (size_t i = 0; i < n; ++i) {
        if (!(std::isfinite(sink[i]) && sink[i] >= 0))
            return PCBPHYS_THERMAL_INVALID;
        if (sink[i] > 0) parent[i] = ambient;
    }
    for (size_t i = 0; i < edges; ++i) {
        if (a[i] < 0 || b[i] < 0 || a[i] >= ambient || b[i] >= ambient ||
            a[i] == b[i] || !(std::isfinite(g[i]) && g[i] > 0))
            return PCBPHYS_THERMAL_INVALID;
        const int u = static_cast<int>(a[i]), v = static_cast<int>(b[i]);
        const int x = root(parent, u), y = root(parent, v);
        if (x != y) parent[x] = y;
        entries.emplace_back(u, v, -g[i]);
        entries.emplace_back(v, u, -g[i]);
        diagonal[u] += g[i];
        diagonal[v] += g[i];
    }
    const int anchor = root(parent, ambient);
    for (int i = 0; i < ambient; ++i) {
        if (root(parent, i) != anchor) return PCBPHYS_THERMAL_UNANCHORED;
        if (!std::isfinite(diagonal[i])) return PCBPHYS_THERMAL_NUMERICAL;
        entries.emplace_back(i, i, diagonal[i]);
    }
    model.matrix.resize(ambient, ambient);
    model.matrix.setFromTriplets(entries.begin(), entries.end());
    model.factor.compute(model.matrix);
    if (model.factor.info() != Eigen::Success || !model.factor.vectorD().allFinite()
        || model.factor.vectorD().minCoeff() <= 0) return PCBPHYS_THERMAL_NUMERICAL;
    return PCBPHYS_THERMAL_OK;
}
} // namespace

extern "C" uint32_t pcbphys_thermal_abi(void) { return 1; }

extern "C" int pcbphys_thermal_create(size_t n, size_t edges, const int64_t* a,
        const int64_t* b, const double* g, const double* sink, pcbphys_thermal_model** out) {
    if (!out || *out || !n || !sink || (edges && (!a || !b || !g)))
        return PCBPHYS_THERMAL_INVALID;
    if (n > 131072 || edges > 6 * n) return PCBPHYS_THERMAL_LIMIT;
    try {
        auto model = std::make_unique<pcbphys_thermal_model>();
        const int status = assemble(n, edges, a, b, g, sink, *model);
        if (status != PCBPHYS_THERMAL_OK) return status;
        *out = model.release();
        return PCBPHYS_THERMAL_OK;
    } catch (const std::bad_alloc&) {
        return PCBPHYS_THERMAL_LIMIT;
    } catch (...) {
        return PCBPHYS_THERMAL_NUMERICAL;
    }
}

extern "C" int pcbphys_thermal_solve(const pcbphys_thermal_model* model, size_t cases,
        const double* power, size_t power_count, double* rise, size_t rise_count) {
    if (!model || !cases || !power || !rise || power == rise)
        return PCBPHYS_THERMAL_INVALID;
    const auto n = static_cast<size_t>(model->matrix.rows());
    if (cases > 64 || n * cases > 4194304) return PCBPHYS_THERMAL_LIMIT;
    if (power_count < n * cases || rise_count < n * cases)
        return PCBPHYS_THERMAL_INVALID;
    try {
        for (size_t i = 0; i < cases; ++i) {
            const Eigen::Map<const Eigen::VectorXd> rhs(power + n * i, n);
            Eigen::Map<Eigen::VectorXd> output(rise + n * i, n);
            if (!rhs.allFinite()) return PCBPHYS_THERMAL_INVALID;
            output = model->factor.solve(rhs);
            if (!output.allFinite()) return PCBPHYS_THERMAL_NUMERICAL;
            const Eigen::VectorXd error = model->matrix * output - rhs;
            if (!error.allFinite() || error.lpNorm<Eigen::Infinity>() >
                    1e-8 * rhs.lpNorm<1>()) return PCBPHYS_THERMAL_NUMERICAL;
        }
        return PCBPHYS_THERMAL_OK;
    } catch (const std::bad_alloc&) {
        return PCBPHYS_THERMAL_LIMIT;
    } catch (...) {
        return PCBPHYS_THERMAL_NUMERICAL;
    }
}

extern "C" void pcbphys_thermal_destroy(pcbphys_thermal_model* model) { delete model; }

namespace {
using Point = std::array<double, 2>;
// A clipped convex triangle acquires at most one vertex per half-plane.
using Polygon = std::array<Point, 12>;

int clip(const Polygon& in, int count, Polygon& out, int axis, double bound, bool lower) {
    if (count <= 0) return count;
    int size = 0;
    Point prev = in[count - 1];
    bool keep = lower ? prev[axis] >= bound : prev[axis] <= bound;
    for (int i = 0; i < count; ++i) {
        const Point p = in[i];
        const bool inside = lower ? p[axis] >= bound : p[axis] <= bound;
        if (keep != inside) {
            const double t = (bound - prev[axis]) / (p[axis] - prev[axis]);
            Point edge{};
            const int other = 1 - axis;
            edge[axis] = bound;
            edge[other] = prev[other] + t * (p[other] - prev[other]);
            if (size == static_cast<int>(out.size())) return -1;
            out[size++] = edge;
        }
        if (inside) {
            if (size == static_cast<int>(out.size())) return -1;
            out[size++] = p;
        }
        prev = p;
        keep = inside;
    }
    return size;
}

double area(const Polygon& poly, int n) {
    double twice = 0;
    for (int i = 2; i < n; ++i) {
        const auto& a = poly[i - 1];
        const auto& b = poly[i];
        twice += (a[0] - poly[0][0]) * (b[1] - poly[0][1])
               - (a[1] - poly[0][1]) * (b[0] - poly[0][0]);
    }
    return 0.5 * std::abs(twice);
}

bool valid_grid(const double* x, size_t n) {
    if (!std::isfinite(x[0])) return false;
    for (size_t i = 1; i <= n; ++i)
        if (!std::isfinite(x[i]) || x[i] <= x[i - 1]) return false;
    return true;
}
} // namespace

extern "C" int pcbphys_thermal_project(size_t triangles, const double* xy,
        size_t nx, size_t ny, const double* x, const double* y, size_t capacity,
        int64_t* triangle, int64_t* cell, double* areas, size_t* used) {
    if (!triangles || !nx || !ny || !xy || !x || !y || !used || !triangle || !cell || !areas)
        return PCBPHYS_THERMAL_INVALID;
    *used = 0;
    if (triangles > 500000 || nx > 131072 || ny > 131072 / nx) return PCBPHYS_THERMAL_LIMIT;
    if (!valid_grid(x, nx) || !valid_grid(y, ny)) return PCBPHYS_THERMAL_INVALID;
    size_t written = 0, work = 0;
    for (size_t k = 0; k < triangles; ++k) {
        Polygon input, a, b;
        double lo[2] = {x[nx], y[ny]}, hi[2] = {x[0], y[0]};
        for (int vertex = 0; vertex < 3; ++vertex) {
            for (int dim = 0; dim < 2; ++dim) {
                const double v = xy[6 * k + 2 * vertex + dim];
                if (!std::isfinite(v)) return PCBPHYS_THERMAL_INVALID;
                input[vertex][dim] = v;
                lo[dim] = std::min(lo[dim], v);
                hi[dim] = std::max(hi[dim], v);
            }
        }
        const double total = area(input, 3);
        if (lo[0] < x[0] || lo[1] < y[0] || hi[0] > x[nx] || hi[1] > y[ny] ||
                !(total > 0 && std::isfinite(total))) return PCBPHYS_THERMAL_INVALID;
        const auto i0 = std::upper_bound(x, x + nx + 1, lo[0]) - x - 1;
        const auto i1 = std::lower_bound(x, x + nx + 1, hi[0]) - x;
        const auto j0 = std::upper_bound(y, y + ny + 1, lo[1]) - y - 1;
        const auto j1 = std::lower_bound(y, y + ny + 1, hi[1]) - y;
        work += static_cast<size_t>(i1 - i0) * static_cast<size_t>(j1 - j0);
        if (work > 3000000) return PCBPHYS_THERMAL_LIMIT;
        for (auto j = j0; j < j1; ++j) {
            for (auto i = i0; i < i1; ++i) {
                int n = clip(input, 3, a, 0, x[i], true);
                n = clip(a, n, b, 0, x[i + 1], false);
                n = clip(b, n, a, 1, y[j], true);
                n = clip(a, n, b, 1, y[j + 1], false);
                if (n < 0) return PCBPHYS_THERMAL_NUMERICAL;
                const double overlap = area(b, n);
                if (!std::isfinite(overlap)) return PCBPHYS_THERMAL_NUMERICAL;
                if (!overlap) continue;
                if (written >= capacity) return PCBPHYS_THERMAL_INVALID;
                triangle[written] = static_cast<int64_t>(k);
                cell[written] = static_cast<int64_t>(j * nx + i);
                areas[written++] = overlap;
            }
        }
    }
    *used = written;
    return PCBPHYS_THERMAL_OK;
}
