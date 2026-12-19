// SPDX-License-Identifier: GPL-3.0-only
// A rectangular conformal coating is not a homogeneous dielectric layer.
// Retain the exact DtN maps above and below the film and solve only its
// nonuniform interior with tensor-product quadratic elements.
#include "field_detail.hpp"
#include <Eigen/SparseCholesky>
#include <utility>

namespace pcbphys::field {
namespace {
using Strips = std::vector<std::pair<double, double>>;
using Sparse = Eigen::SparseMatrix<double>;
using Dense = Eigen::MatrixXd;
using Entry = Eigen::Triplet<double>;

Vec from_corner(double a, double b, int n) {
    double length = std::abs(b - a);
    auto x = graded(length, length > 1. + 1e-10 ? 1. : length, n);
    for (auto &v : x) v = b < a ? a - v : a + v;
    return x;
}

Vec between(double a, double b, int n) {
    double mid = (a + b) * .5;
    Vec lo = from_corner(a, mid, n), hi = from_corner(b, mid, n);
    lo.pop_back();
    lo.insert(lo.end(), hi.rbegin(), hi.rend());
    return lo;
}

Vec film_edges(const Strips &strips, const Params &p) {
    const double d = p.coat;
    const int n = p.n / 2;
    Vec x;
    auto append = [&](const Vec &v) { x.insert(x.end(), v.begin(), v.end() - 1); };
    Vec far = graded(p.extent - d, 1., p.n);
    for (auto i = far.rbegin(); i != far.rend() - 1; ++i) x.push_back(-*i - d);
    for (size_t i = 0; i < strips.size(); ++i) {
        auto [left, right] = strips[i];
        double before = d, after = d;
        if (i) {
            double prev = strips[i - 1].second;
            before = std::min(d, (left - prev) * .5);
            if (left - prev > 2 * d + 1e-12) append(between(prev + d, left - d, n));
        }
        if (i + 1 < strips.size()) after = std::min(d, (strips[i + 1].first - right) * .5);
        Vec outside = from_corner(left, left - before, n);
        x.insert(x.end(), outside.rbegin(), outside.rend() - 1);
        append(between(left, right, n));
        append(from_corner(right, right + after, n));
    }
    for (double v : far) x.push_back(strips.back().second + d + v);
    for (size_t i = 1; i < x.size(); ++i) check(x[i] - x[i - 1] >= 1e-11);
    return x;
}

Vec film_levels(const Params &p) {
    Vec levels = {0., p.coat, p.t, p.t + p.coat};
    std::sort(levels.begin(), levels.end());
    levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
    Vec y{0.};
    for (size_t j = 1; j < levels.size(); ++j) {
        check(levels[j] - levels[j - 1] >= 1e-6);
        Vec band = between(levels[j - 1], levels[j], std::max(2, p.n / 3));
        y.insert(y.end(), band.begin() + 1, band.end());
    }
    for (size_t i = 1; i < y.size(); ++i) check(y[i] > y[i - 1]);
    return y;
}

Sparse assemble(const Params &p, const Vec &x, const Vec &y, const Strips &strips,
                const Matrix &lower, const Matrix &upper) {
    const int nx = lower.rows, ny = 2 * static_cast<int>(y.size()) - 1;
    std::vector<Entry> entries;
    entries.reserve(81 * (x.size() - 1) * (y.size() - 1) + 2 * nx * nx);
    constexpr double m[3][3] = {{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}};
    constexpr double k[3][3] = {{7, -8, 1}, {-8, 16, -8}, {1, -8, 7}};
    for (int i = 0; i < nx / 2; ++i) {
        double dx = x[i + 1] - x[i], center = (x[i] + x[i + 1]) * .5;
        bool side = false;
        for (auto [a, b] : strips) side |= center >= a - p.coat && center <= b + p.coat;
        for (int j = 0; j < ny / 2; ++j) {
            double dy = y[j + 1] - y[j];
            double er = side || (y[j] + y[j + 1]) * .5 < p.coat ? p.coat_er : 1.;
            // My (x) Kx + Ky (x) Mx. The local permittivity is constant.
            double horizontal = er * dy / dx / 90.;
            double vertical = er * dx / dy / 90.;
            int offset = 2 * (i + nx * j);
            for (int a = 0; a < 9; ++a)
                for (int b = 0; b < 9; ++b) {
                    double value = horizontal * m[a / 3][b / 3] * k[a % 3][b % 3]
                                 + vertical * k[a / 3][b / 3] * m[a % 3][b % 3];
                    entries.emplace_back(offset + a % 3 + nx * (a / 3),
                                         offset + b % 3 + nx * (b / 3), value);
                }
        }
    }
    const int top = (ny - 1) * nx;
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < nx; ++j) {
            entries.emplace_back(i, j, lower(i, j));
            entries.emplace_back(top + i, top + j, upper(i, j));
        }
    Sparse a(nx * ny, nx * ny);
    a.setFromTriplets(entries.begin(), entries.end());
    return a;
}

void fill_voltage(const Sparse &a, const Dense &fixed, const std::vector<int> &free,
                  int dof, Dense &v) {
    Sparse h(dof, dof);
    std::vector<Entry> lower;
    lower.reserve(a.nonZeros() / 2 + a.cols());
    Dense rhs = Dense::Zero(dof, fixed.cols());
    for (int j = 0; j < a.outerSize(); ++j)
        for (Sparse::InnerIterator it(a, j); it; ++it) {
            int i = free[it.row()];
            if (i < 0) continue;
            if (free[j] < 0) rhs.row(i) -= it.value() * fixed.row(j);
            else if (i >= free[j]) lower.emplace_back(i, free[j], it.value());
        }
    h.setFromTriplets(lower.begin(), lower.end());
    Eigen::SimplicialLDLT<Sparse> ldlt;
    ldlt.compute(h);
    check(ldlt.info() == Eigen::Success && ldlt.vectorD().minCoeff() > 0);
    Dense solved = ldlt.solve(rhs);
    check(ldlt.info() == Eigen::Success && solved.allFinite());
    v = fixed;
    for (int i = 0; i < v.rows(); ++i)
        if (free[i] >= 0) v.row(i) = solved.row(free[i]);
}
} // namespace

void coated(const Lapack &lib, const Params &p, Result &out) {
    Strips strips{{0., p.width_a}};
    if (p.strips == 2) strips.emplace_back(p.width_a + p.gap, p.width_a + p.gap + p.width_b);
    Vec x = film_edges(strips, p), y = film_levels(p);
    Modes modes(lib, x, 0, static_cast<int>(x.size()) - 1, false, false);
    Matrix bottom = modes.grounded_stack(lib, p.lower);
    Matrix top = modes.admittance(lib, p.extent, false);
    const int nx = bottom.rows, ny = 2 * static_cast<int>(y.size()) - 1;
    out.x_nodes = nx;
    Sparse a = assemble(p, x, y, strips, bottom, top);
    Vec xp = nodes(x), yp = nodes(y);
    Dense fixed = Dense::Zero(nx * ny, p.strips);
    std::vector<int> free(nx * ny, -1);
    int dof = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int at = j * nx + i;
            bool clamped = false;
            if (yp[j] <= p.t + 1e-12)
                for (int k = 0; k < p.strips; ++k)
                    if (xp[i] >= strips[k].first - 1e-12 && xp[i] <= strips[k].second + 1e-12) {
                        fixed(at, k) = 1.;
                        clamped = true;
                    }
            if (!clamped) free[at] = dof++;
        }
    Dense v;
    fill_voltage(a, fixed, free, dof, v);
    Dense flux = a * v;
    Dense q = fixed.transpose() * flux;
    check(flux.allFinite() && q.allFinite());
    double scale = q.diagonal().minCoeff();
    check(scale > 0);
    if (p.strips == 2) {
        double mutual = .5 * (q(0, 1) + q(1, 0));
        check(q(0, 0) * q(1, 1) > mutual * mutual);
    }
    Dense ground = Eigen::Map<const Dense>(bottom.data(), nx, nx) * v.topRows(nx);
    out.charge_balance_rel = (q.colwise().sum() - ground.colwise().sum()).cwiseAbs().maxCoeff() / scale;
    out.energy_charge_rel = std::max((q - q.transpose()).cwiseAbs().maxCoeff(),
                                     (q - v.transpose() * flux).cwiseAbs().maxCoeff()) / scale;
    double err = 0;
    for (int i = 0; i < flux.rows(); ++i)
        if (free[i] >= 0) err = std::max(err, flux.row(i).cwiseAbs().maxCoeff());
    out.interface_residual_rel = err / scale;
    for (double value : {out.energy_charge_rel, out.charge_balance_rel, out.interface_residual_rel})
        check(value >= 0 && value < 1e-7);
    for (int i = 0; i < p.strips; ++i)
        for (int j = 0; j < p.strips; ++j)
            out.c[i * p.strips + j] = (q(i, j) + q(j, i)) * (p.eps * .5);
}

} // namespace pcbphys::field
