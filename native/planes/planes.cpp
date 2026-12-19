// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys_planes.h"
#include "../pdn/pcbphys_pdn.h"

#include <Eigen/Eigenvalues>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <new>
#include <vector>

namespace {
using Sparse = Eigen::SparseMatrix<double>;
using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
using Z = std::complex<double>;
using Index = Eigen::Index;
constexpr size_t max_ports = 16;

struct Numerical {};
struct Invalid {};

void check(bool test) {
    if (!test) throw Numerical{};
}

// Q^T K Q = I. Diagonalize Q^T M Q once so every subsequent frequency
// only changes the diagonal resolvent and the small external network.
struct Reduction {
    Vector lambda;
    Matrix coupling;

    void build(const Sparse& mass, const Matrix& basis, Index count, const Matrix& rhs) {
        if (!count) return;
        const auto q = basis.leftCols(count);
        const Matrix reduced = q.transpose() * (mass * q);
        Eigen::SelfAdjointEigenSolver<Matrix> eig(reduced);
        check(eig.info() == Eigen::Success);
        lambda = eig.eigenvalues();
        check(lambda.allFinite() && lambda.minCoeff() > 0);
        coupling = eig.eigenvectors().transpose() * (q.transpose() * rhs);
        check(coupling.allFinite());
    }

    void spread(size_t p, Z z, Z y, Z* dest) const {
        const Z a = z * y;
        std::fill_n(dest, p * p, Z{});
        for (Index k = 0; k < lambda.size(); ++k) {
            const Z factor = z / (1.0 + a * lambda[k]);
            for (size_t i = 0; i < p; ++i) {
                const Z row = factor * coupling(k, i);
                for (size_t j = i; j < p; ++j) dest[i * p + j] += row * coupling(k, j);
            }
        }
        for (size_t i = 0; i < p; ++i)
            for (size_t j = 0; j < i; ++j) dest[i * p + j] = dest[j * p + i];
    }
};

bool valid_mesh(const pcbphys_planes_mesh& m) {
    return m.nodes >= 3 && m.nodes <= 80000 && m.cells && m.cells <= 2 * m.nodes
        && m.ports && m.ports <= max_ports && m.steps >= 4 && m.steps <= 12
        && m.nodes * m.ports * m.steps <= 4000000
        && m.xy_mm && m.xy_count == 2 * m.nodes
        && m.triangles && m.index_count == 3 * m.cells && m.port && m.labels == m.cells;
}

void assemble(const pcbphys_planes_mesh& mesh, Sparse& k, Sparse& m, Matrix& load) {
    using Triplet = Eigen::Triplet<double>;
    std::vector<Triplet> stiffness, mass;
    stiffness.reserve(mesh.cells * 9);
    mass.reserve(mesh.cells * 9);
    for (size_t t = 0; t < mesh.cells; ++t) {
        const auto* idx = mesh.triangles + 3 * t;
        const int port = mesh.port[t];
        if (port < -1 || port >= static_cast<int>(mesh.ports)) throw Invalid{};
        double x[3], y[3], dx[3], dy[3];
        for (unsigned i = 0; i < 3; ++i) {
            if (idx[i] >= mesh.nodes) throw Invalid{};
            x[i] = mesh.xy_mm[2 * idx[i]];
            y[i] = mesh.xy_mm[2 * idx[i] + 1];
            if (!(std::abs(x[i]) <= 1e5 && std::abs(y[i]) <= 1e5)) throw Invalid{};
        }
        const double cross = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
        const double area = 0.5e-6 * cross;
        for (unsigned i = 0; i < 3; ++i) {
            dx[i] = x[(i + 1) % 3] - x[(i + 2) % 3];
            dy[i] = y[(i + 1) % 3] - y[(i + 2) % 3];
            if (!(cross > 1e-8 * (dx[i] * dx[i] + dy[i] * dy[i]))) throw Invalid{};
        }
        for (unsigned i = 0; i < 3; ++i) {
            if (port >= 0) load(idx[i], port) += area / 3;
            for (unsigned j = 0; j < 3; ++j) {
                const double value = (dx[i] * dx[j] + dy[i] * dy[j]) / (2 * cross);
                stiffness.emplace_back(idx[i], idx[j], value);
                mass.emplace_back(idx[i], idx[j], area * (i == j ? 2 : 1) / 12);
            }
        }
    }
    k.setFromTriplets(stiffness.begin(), stiffness.end());
    m.setFromTriplets(mass.begin(), mass.end());
}

bool finite(const double* v, size_t count) {
    return std::all_of(v, v + count, [](double x) { return std::isfinite(x); });
}

struct Location {
    size_t left = 0, right = 0;
    double before = 0, after = 0;
};

// Interval for the dominant sampled peak. The neighbours on either side
// admit finite frequency resolution. Disjoint competitive peaks are refused.
int locate(const pcbphys_planes_curve& c, pcbphys_planes_peak& peak, Location& loc) {
    const size_t n = c.count;
    const auto *f = c.hz, *a = c.mohm, *r = c.radius_mohm;
    if (n < 3 || n > 24576 || !f || !a || !r) return PCBPHYS_PLANES_INVALID;
    size_t k = 0;
    double lower = 0, upper = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!(f[i] >= 1 && f[i] <= 1e10 && (!i || f[i] > f[i - 1]) &&
              a[i] >= 0 && r[i] >= 0 && std::isfinite(a[i] + r[i])))
            return PCBPHYS_PLANES_INVALID;
        if (a[i] > a[k]) k = i;
        lower = std::max(lower, a[i] - r[i]);
        upper = std::max(upper, a[i] + r[i]);
    }
    if (k == 0 || k + 1 == n || !(lower > 0)) return PCBPHYS_PLANES_UNRESOLVED_PEAK;
    size_t lo = k, hi = k;
    for (size_t i = 0; i < n; ++i) {
        if (a[i] + r[i] >= lower) {
            lo = std::min(lo, i);
            hi = std::max(hi, i);
        }
    }
    if (!lo || hi + 1 == n || f[hi + 1] > 1.25 * f[lo - 1])
        return PCBPHYS_PLANES_UNRESOLVED_PEAK;
    for (size_t i = lo; i <= hi; ++i)
        if (a[i] + r[i] < lower) return PCBPHYS_PLANES_UNRESOLVED_PEAK;
    for (int sign : {-1, 1}) {
        double valley = a[k];
        for (int j = static_cast<int>(k) + sign; j >= 0 && j < static_cast<int>(n); j += sign) {
            const size_t i = static_cast<size_t>(j);
            valley = std::min(valley, a[i]);
            if (i && i + 1 < n && a[i] > a[i - 1] && a[i] >= a[i + 1] &&
                a[i] >= 0.1 * a[k] && valley <= 0.998 * a[i]) {
                if (sign < 0) {
                    if (!loc.left++) loc.before = f[i];
                } else {
                    if (!loc.right++) loc.after = f[i];
                }
            }
        }
        if (valley > 0.998 * a[k]) return PCBPHYS_PLANES_UNRESOLVED_PEAK;
    }
    peak = {f[k], a[k], f[lo - 1], f[hi + 1], lower, upper};
    return 0;
}

pcbphys_planes_slope slope(const pcbphys_planes_peak* p, double d, bool freq) {
    const auto log_ratio = [](double a, double b) { return std::log(a) - std::log(b); };
    double val[2], low[2], high[2];
    for (unsigned i = 0; i < 2; ++i) {
        const auto &a = p[i], &b = p[4 - i];
        const double step = d / (i + 1);
        const double dx = std::log1p(step) - std::log1p(-step);
        val[i] = log_ratio(freq ? b.hz : b.mohm, freq ? a.hz : a.mohm) / dx;
        low[i] = log_ratio(freq ? b.low_hz : b.low_mohm, freq ? a.high_hz : a.high_mohm) / dx;
        high[i] = log_ratio(freq ? b.high_hz : b.high_mohm, freq ? a.low_hz : a.low_mohm) / dx;
    }
    const double drift = std::abs(val[0] - val[1]);
    return {val[1], val[0], std::min(low[0], low[1]) - drift, std::max(high[0], high[1]) + drift};
}
} // namespace

struct pcbphys_planes_model {
    size_t ports;
    double area;
    Reduction full, short_order;

    pcbphys_planes_model(const pcbphys_planes_mesh& mesh, pcbphys_planes_info& info)
        : ports(mesh.ports) {
        const Index n = static_cast<Index>(mesh.nodes), p = static_cast<Index>(ports);
        Sparse k(n, n), m(n, n);
        Matrix load = Matrix::Zero(n, p);
        assemble(mesh, k, m, load);
        const Vector lump = m * Vector::Ones(n);
        if (!(lump.minCoeff() > 0)) throw Invalid{};
        area = lump.sum();
        // Subtract the constant mode as a normalized sheet current. Keep
        // this mode separately in the augmented termination KCL equation.
        for (Index j = 0; j < p; ++j) {
            const double patch = load.col(j).sum();
            if (!(patch > 0)) throw Invalid{};
            load.col(j) /= patch;
            load.col(j) -= lump / area;
        }
        // Fix one voltage only during Poisson solves, then restore M-mean zero.
        Eigen::SimplicialLDLT<Sparse> lu;
        lu.compute(k.topLeftCorner(n - 1, n - 1));
        check(lu.info() == Eigen::Success && lu.vectorD().minCoeff() > 0);
        Matrix basis(n, p * mesh.steps);
        Index rank = 0, previous = 0, reduced = 0;
        double error = 0;
        for (size_t step = 0; step < mesh.steps; ++step) {
            if (step == mesh.steps - 2) reduced = rank;
            const Index end = rank;
            Matrix rhs = step ? Matrix(m * basis.middleCols(previous, end - previous)) : load;
            for (Index j = 0; j < rhs.cols() && rank < n - 1; ++j) {
                Vector b = rhs.col(j);
                b -= lump * (b.sum() / area);
                if (!step && b.norm() < 1e-13) continue; // exact uniform port
                Vector v(n);
                v.head(n - 1) = lu.solve(b.head(n - 1));
                v[n - 1] = 0;
                check(lu.info() == Eigen::Success && v.allFinite());
                const double scale = (k.cwiseAbs() * v.cwiseAbs() + b.cwiseAbs()).maxCoeff();
                error = std::max(error, (k * v - b).cwiseAbs().maxCoeff() / std::max(scale, 1e-300));
                v.array() -= lump.dot(v) / area;
                const double norm2 = v.dot(k * v);
                check(norm2 > 0 && std::isfinite(norm2));
                if (rank) {
                    const auto q = basis.leftCols(rank);
                    for (int pass = 0; pass < 2; ++pass) {
                        const Vector projection = q.transpose() * (k * v);
                        v.noalias() -= q * projection;
                    }
                }
                v.array() -= lump.dot(v) / area;
                const double next = v.dot(k * v);
                if (next <= norm2 * 1e-20) continue;
                basis.col(rank++) = v / std::sqrt(next);
            }
            if (rank == end || rank >= n - 1) {
                if (step < mesh.steps - 2) reduced = rank;
                break;
            }
            previous = end;
        }
        check(error <= 1e-8 && basis.leftCols(rank).allFinite());
        full.build(m, basis, rank, load);
        short_order.build(m, basis, reduced, load);
        info = {};
        info.area_m2 = area;
        info.poisson_residual = error;
        info.modes = static_cast<size_t>(rank);
        info.check_modes = static_cast<size_t>(reduced);
        for (Index i = 0; i < rank; ++i) {
            info.k2[i] = 1 / full.lambda[i];
            check(std::isfinite(info.k2[i]));
        }
    }

    int block(const Reduction& reduction, size_t count, const double* z, const double* y,
              const double* shunt, double* out, double& residual) const {
        std::vector<Z> spread(count * ports * ports), common(count);
        for (size_t i = 0; i < count; ++i) {
            const Z sheet(z[2 * i], z[2 * i + 1]), adm(y[2 * i], y[2 * i + 1]);
            common[i] = area * adm;
            reduction.spread(ports, sheet, adm, spread.data() + i * ports * ports);
        }
        double err = 0;
        if (pcbphys_pdn_terminate(static_cast<uint32_t>(count), static_cast<uint32_t>(ports),
                reinterpret_cast<const double*>(spread.data()), shunt,
                reinterpret_cast<const double*>(common.data()), out, &err) ||
            !(err <= 1e-9) || !finite(out, 2 * count * ports * ports))
            return PCBPHYS_PLANES_NUMERICAL;
        residual = std::max(residual, err);
        return 0;
    }
};

extern "C" uint32_t pcbphys_planes_abi(void) { return 1; }

extern "C" int pcbphys_planes_create(const pcbphys_planes_mesh* mesh,
                                      pcbphys_planes_info* info, pcbphys_planes_model** out) {
    if (!out) return PCBPHYS_PLANES_INVALID;
    *out = nullptr;
    if (!mesh || !info || !valid_mesh(*mesh)) return PCBPHYS_PLANES_INVALID;
    try {
        auto model = std::make_unique<pcbphys_planes_model>(*mesh, *info);
        *out = model.release();
        return 0;
    } catch (const Invalid&) { return PCBPHYS_PLANES_INVALID; }
      catch (const std::bad_alloc&) { return PCBPHYS_PLANES_RESOURCE; }
      catch (...) { return PCBPHYS_PLANES_NUMERICAL; }
}

extern "C" void pcbphys_planes_destroy(pcbphys_planes_model* model) { delete model; }

extern "C" int pcbphys_planes_solve(
    const pcbphys_planes_model* model, size_t f, const double* z, const double* y, size_t each,
    const double* shunt, size_t sy, double* loaded, size_t sz, double* lower, size_t sl,
    double* residual) {
    if (!model || !f || f > 4096 || !z || !y || !shunt || !loaded || !residual ||
        each != 2 * f || sy != each * model->ports || sz != sy * model->ports ||
        (lower ? sl != sz : sl != 0) || !finite(z, each) || !finite(y, each) || !finite(shunt, sy))
        return PCBPHYS_PLANES_INVALID;
    try {
        *residual = 0;
        const int status = model->block(model->full, f, z, y, shunt, loaded, *residual);
        if (status || !lower) return status;
        return model->block(model->short_order, f, z, y, shunt, lower, *residual);
    } catch (const std::bad_alloc&) { return PCBPHYS_PLANES_RESOURCE; }
      catch (...) { return PCBPHYS_PLANES_NUMERICAL; }
}

extern "C" int pcbphys_planes_sensitivity(
    const pcbphys_planes_curve* curves, size_t count, double d, pcbphys_planes_change* out) {
    if (!curves || count != 5 || !out || !(d >= 0.001 && d <= 0.2))
        return PCBPHYS_PLANES_INVALID;
    Location loc[5];
    for (unsigned i = 0; i < 5; ++i) {
        const int status = locate(curves[i], out->peaks[i], loc[i]);
        if (status) return status;
        if (curves[i].hz[0] != curves[0].hz[0] ||
            curves[i].hz[curves[i].count - 1] != curves[0].hz[curves[0].count - 1])
            return PCBPHYS_PLANES_INVALID;
    }
    const double base = out->peaks[2].hz;
    for (unsigned i = 0; i < 5; ++i) {
        const double f = out->peaks[i].hz;
        if (loc[i].left != loc[2].left || loc[i].right != loc[2].right ||
            std::abs(std::log(f / base)) > 3 * d ||
            (loc[2].before && f * f <= base * loc[2].before) ||
            (loc[2].after && f * f >= base * loc[2].after))
            return PCBPHYS_PLANES_PEAK_SWITCH;
    }
    out->frequency = slope(out->peaks, d, true);
    out->magnitude = slope(out->peaks, d, false);
    return 0;
}
