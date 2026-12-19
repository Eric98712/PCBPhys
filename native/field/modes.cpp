// SPDX-License-Identifier: GPL-3.0-only
// Horizontal P2 modes and exact vertical dielectric propagation.
#include "field_detail.hpp"
#include <utility>

namespace pcbphys::field {
static_assert(sizeof(int) == 4, "BLAS integer ABI must be LP64");

Vec graded(double length, double knee, int n) {
    check(length > 0 && knee > 0);
    // Keep the exact endpoint. A nearly zero-width last segment can make
    // the long-wavelength modes inaccurate despite good charge residuals.
    if (length - knee <= 1e-8) knee = length;
    Vec x(n + 1);
    for (int i = 0; i <= n; ++i) {
        double f = static_cast<double>(i) / n;
        x[i] = knee * ((f * f) * (f * f));
    }
    if (length > knee) {
        const int count = std::max(1, static_cast<int>(std::ceil(n * std::log2(length / knee) / 4)));
        const double lo = std::log10(knee);
        const double step = (std::log10(length) - lo) / count;
        for (int i = 1; i < count; ++i) x.push_back(std::pow(10., lo + i * step));
        x.push_back(length);
    }
    return x;
}

Vec nodes(const Vec &edges) {
    Vec x(2 * edges.size() - 1);
    for (size_t i = 0; i + 1 < edges.size(); ++i) {
        x[2 * i] = edges[i];
        x[2 * i + 1] = .5 * (edges[i] + edges[i + 1]);
    }
    x.back() = edges.back();
    return x;
}

namespace {
// G is D L^-T where M=L L^T is the consistent P2 mass and K=D^T D.
// Do not form G^T G. The n^-4 element grading would square an already large
// condition number and corrupt the long-wavelength modes.
Matrix right_vectors(const Lapack &lib, Matrix &g, Vec &sigma) {
    int m = g.rows, n = g.cols, info = 0, lwork = -1;
    char all = 'A';
    Matrix u(m, m), vt(n, n);
    double query = 0;
    std::vector<int> index(8 * std::min(m, n));
    auto svd = [&](double *work) {
        lib.gesdd(&all, &m, &n, g.data(), &m, sigma.data(), u.data(), &m,
                  vt.data(), &n, work, &lwork, index.data(), &info);
        check(!info);
    };
    svd(&query);
    check(within(query, 1, 100000000));
    lwork = static_cast<int>(query);
    Vec work(lwork);
    svd(work.data());
    for (int i = 0; i < std::min(m, n); ++i)
        check(std::isfinite(sigma[i]) && sigma[i] > 0);
    // If m=n-1, sigma[n-1] was initialized to zero and VT's last row is
    // the null vector (the strip with neither vertical end fixed).
    return vt;
}
} // namespace

Modes::Modes(const Lapack &lib, const Vec &edges, int start, int stop, bool left, bool right)
    : k(2 * (stop - start) + 1 - int(left) - int(right)),
      dual(static_cast<int>(k.size()), static_cast<int>(k.size())) {
    int m = 2 * (stop - start), n = dual.rows;
    check(n >= 1 && n <= 2048);
    if (lib.cache) {
        // D and M see only element widths and the two wall conditions. Keep
        // every bit of the actual widths, including any rounding on translation.
        key = {MODES, double(left), double(right)};
        for (int e = start; e < stop; ++e) key.push_back(edges[e + 1] - edges[e]);
        if (lib.find(key, k, &dual.values)) return;
    }
    Matrix mass(n, n), dt(n, m);
    constexpr double weights[3][3] = {{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}};
    const double root3 = std::sqrt(3.);
    const double gradient[2][3] = {{-1, 0, 1}, {2 / root3, -4 / root3, 2 / root3}};
    for (int e = start; e < stop; ++e) {
        double dx = edges[e + 1] - edges[e];
        check(dx > 0);
        double root = std::sqrt(dx);
        int pos = (e - start) * 2;
        for (int a = 0; a < 3; ++a) {
            int i = pos + a - int(left);
            if (i < 0 || i >= n) continue;
            for (int b = 0; b <= a; ++b) {
                int j = pos + b - int(left);
                if (j >= 0) mass(i, j) += dx * (weights[a][b] / 30);
            }
            for (int b = 0; b < 2; ++b) dt(i, pos + b) = gradient[b][a] / root;
        }
    }
    char lower = 'L', normal = 'N';
    int info = 0;
    lib.potrf(&lower, &n, mass.data(), &n, &info);
    check(!info);
    lib.trtrs(&lower, &normal, &normal, &n, &m, mass.data(), &n, dt.data(), &n, &info);
    check(!info);
    Matrix g(m, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            g(j, i) = dt(i, j);
    Matrix vt = right_vectors(lib, g, k);
    // L retains half-bandwidth two. Compute L V in O(n^2).
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int l = std::max(0, i - 2); l <= i; ++l)
                dual(i, j) += mass(i, l) * vt(j, l);
    lib.put(key, k, dual.values);
}

Matrix Modes::face(const Lapack &lib, const Vec &factors) const {
    int n = dual.rows;
    Matrix lhs(n, n), a(n, n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            lhs(i, j) = dual(i, j) * factors[j];
    char normal = 'N', transpose = 'T';
    double alpha = 1, beta = 0;
    // BLAS does not mutate the right-hand operand but the C API has no const.
    lib.gemm(&normal, &transpose, &n, &n, &n, &alpha, lhs.data(), &n,
             const_cast<double *>(dual.values.data()), &n, &beta, a.data(), &n);
    a.symmetrize();
    return a;
}

Matrix Modes::admittance(const Lapack &lib, double h, bool grounded) const {
    Vec map_key;
    if (lib.cache) {
        map_key = key;
        map_key[0] = FACE;
        map_key.push_back(h);
        map_key.push_back(double(grounded));
        Matrix cached(dual.rows, dual.rows);
        if (lib.find(map_key, cached.values)) return cached;
    }
    Vec factor(k.size());
    for (size_t i = 0; i < k.size(); ++i) {
        const double z = k[i] * h;
        const double f = std::tanh(z);
        factor[i] = grounded ? (z == 0 ? 1 / h : k[i] / f) : k[i] * f;
    }
    Matrix out = face(lib, factor);
    lib.put(map_key, out.values);
    return out;
}

Matrix Modes::grounded_stack(const Lapack &lib, const Plies &plies) const {
    if (plies.size() == 1) {
        Matrix a = admittance(lib, plies.front().height_mm, true);
        for (double &v : a.values) v *= plies.front().er;
        return a;
    }
    Vec factor(k.size());
    for (size_t i = 0; i < k.size(); ++i) {
        auto ply = plies.rbegin();
        double z = k[i] * ply->height_mm;
        double a = ply->er * (z == 0 ? 1 / ply->height_mm : k[i] / std::tanh(z));
        while (++ply != plies.rend()) {
            double f = std::tanh(k[i] * ply->height_mm);
            // Use the analytic DC limit of tanh(k h)/k.
            double ratio = k[i] == 0 ? ply->height_mm : f / k[i];
            a = (a + ply->er * k[i] * f) / (1 + a * ratio / ply->er);
        }
        factor[i] = a;
    }
    return face(lib, factor);
}

} // namespace pcbphys::field
