// SPDX-License-Identifier: GPL-3.0-only
// Quasi-static P2 section solve. Both the mirror and unequal-strip problems
// share the same variational face assembly and independent charge checks.
#include "field_detail.hpp"
#include <new>

namespace pcbphys::field {

Params::Params(const Spec &s) {
    require(s.kind >= PCBPHYS_FIELD_SYMMETRIC && s.kind <= PCBPHYS_FIELD_COATED);
    require(s.resolution >= 4 &&
            s.resolution <= (s.kind == PCBPHYS_FIELD_SYMMETRIC ? 48u : 32u));
    n = static_cast<int>(s.resolution);
    require(s.lower && s.lower_count && s.lower_count <= 64 &&
            s.upper_count <= 64 && (!s.upper_count || s.upper));
    require(within(s.extent_h, 6, 96) && within(s.epsilon_0, 8e-12, 9e-12));
    extent = s.extent_h;
    eps = s.epsilon_0;
    wall = s.wall_er;
    require(within(wall, 1, 30) && (s.upper_count || wall == 1));
    require(std::isfinite(s.height_mm) && s.height_mm > 0);
    auto height = [](const pcbphys_field_ply *a, uint32_t count) {
        double y = 0;
        for (uint32_t i = 0; i < count; ++i) {
            require(a[i].height_mm > 0 && within(a[i].er, 1, 30));
            y += a[i].height_mm;
        }
        require(std::isfinite(y));
        return y;
    };
    require(std::abs(height(s.lower, s.lower_count) - s.height_mm) <= 1e-10);
    const double top = height(s.upper, s.upper_count);
    const double unit = top ? std::min(s.height_mm, top) : s.height_mm;
    require(std::max(s.height_mm, top) <= 30 * unit);
    h_low = s.height_mm / unit;
    h_high = top / unit;
    auto normalize = [unit](const pcbphys_field_ply *a, uint32_t count) {
        Plies result;
        for (uint32_t i = 0; i < count; ++i) {
            double h = a[i].height_mm / unit;
            require(h > 0 && std::isfinite(h));
            result.push_back({h, a[i].er});
        }
        return result;
    };
    lower = normalize(s.lower, s.lower_count);
    upper = normalize(s.upper, s.upper_count);
    er = lower.front().er;
    strip = lower.size() == upper.size() && wall == er;
    for (size_t i = 0; strip && i < lower.size(); ++i)
        strip = (s.lower[i].height_mm == s.upper[i].height_mm &&
                 lower[i].er == er && upper[i].er == er);
    layered = !strip && (!upper.empty() || lower.size() > 1);
    width_a = s.width_a_mm / unit;
    width_b = s.width_b_mm / unit;
    gap = s.gap_mm / unit;
    t = s.copper_mm / unit;
    strips = width_b == 0 ? 1 : 2;
    require(within(width_a, .03, 30) && (t == 0 || within(t, 1e-10, 1)));
    require(strips == 1 ? (gap == 0 && s.kind != PCBPHYS_FIELD_FULL)
                        : (within(width_b, .03, 30) && within(gap, .03, 30)));
    if (s.kind == PCBPHYS_FIELD_SYMMETRIC && strips == 2) require(width_a == width_b);
    coat = s.coat_mm / unit;
    coat_er = s.coat_er;
    if (s.kind == PCBPHYS_FIELD_COATED)
        require(upper.empty() && t >= .005 && within(coat, .005, .5) && within(coat_er, 1, 30));
    else
        require(coat == 0 && coat_er == 0);
}

namespace {
struct Grid {
    Vec x;
    int a, b, d = 0, e = 0; // Electrode endpoints, in element-edge indices.
    int last() const { return static_cast<int>(x.size()) - 1; }
    void validate() const {
        for (int i = 0; i < last(); ++i) check(x[i + 1] > x[i]);
    }
};

Grid mirror_grid(const Params &p) {
    Grid g;
    const double w = p.width_a, outer = std::min(w * .5, 1.);
    Vec right = graded(w * .5, outer, p.n);
    Vec tail = graded(p.extent, outer, p.n);
    if (p.strips == 1) {
        for (auto i = right.rbegin(); i != right.rend(); ++i) g.x.push_back(w * .5 - *i);
        g.a = 0;
    } else {
        const double a = p.gap * .5, knee = std::min(outer, a);
        Vec left = graded(a, knee, p.n), mid = graded(w * .5, knee, p.n);
        for (auto i = left.rbegin(); i != left.rend(); ++i) g.x.push_back(a - *i);
        g.a = g.last();
        for (auto i = mid.begin() + 1; i != mid.end(); ++i) g.x.push_back(a + *i);
        for (auto i = right.rbegin() + 1; i != right.rend(); ++i) g.x.push_back(a + w - *i);
    }
    g.b = g.last();
    double edge = g.x.back();
    for (auto i = tail.begin() + 1; i != tail.end(); ++i) g.x.push_back(edge + *i);
    g.validate();
    return g;
}

Grid full_grid(const Params &p) {
    Grid g;
    auto both = [&](double offset, double span, double knee_l, double knee_r) {
        Vec lo = graded(span * .5, knee_l, p.n), hi = graded(span * .5, knee_r, p.n);
        for (auto i = lo.begin() + 1; i != lo.end(); ++i) g.x.push_back(offset + *i);
        for (auto i = hi.rbegin() + 1; i != hi.rend(); ++i) g.x.push_back(offset + (span - *i));
    };
    double outer1 = std::min(1., p.width_a * .5), outer2 = std::min(1., p.width_b * .5);
    double inner1 = std::min(outer1, p.gap * .5), inner2 = std::min(outer2, p.gap * .5);
    Vec left = graded(p.extent, outer1, p.n), right = graded(p.extent, outer2, p.n);
    for (auto i = left.rbegin(); i != left.rend(); ++i) g.x.push_back(-*i);
    g.a = g.last();
    both(0, p.width_a, outer1, inner1);
    g.b = g.last();
    both(p.width_a, p.gap, inner1, inner2);
    g.d = g.last();
    both(p.width_a + p.gap, p.width_b, inner2, outer2);
    g.e = g.last();
    const double edge = g.x.back();
    for (auto i = right.begin() + 1; i != right.end(); ++i) g.x.push_back(edge + *i);
    g.validate();
    return g;
}

// Unknowns are the two face potentials. Subtract a linear baseline in the
// side gaps so each vertical metal wall imposes homogeneous Dirichlet data.
struct Faces {
    std::vector<int> free, electrode;
    Matrix even, odd, base, direct;
    int count() const { return static_cast<int>(free.size()); }
    Faces(const Lapack &lib, const Params &p, const Grid &g, bool full, bool anti, bool strip)
        : even(0, 0), odd(0, 0), base(0, 0), direct(full ? 2 : 1, full ? 2 : 1) {
        Vec x = nodes(g.x);
        for (int j = int(anti); j < static_cast<int>(x.size()); ++j) {
            int which = j >= 2 * g.a && j <= 2 * g.b ? 0 : -1;
            if (full && j >= 2 * g.d && j <= 2 * g.e) which = 1;
            if (which == -1) free.push_back(j - int(anti));
            electrode.push_back(which);
        }
        const int f = count();
        even = Matrix(f, f);
        odd = Matrix(f, f);
        base = Matrix(f, direct.rows);
        if (full) {
            const double gap = g.x[g.d] - g.x[g.b];
            for (int j = 0; j < f; ++j) {
                double u = std::clamp((x[free[j]] - g.x[g.b]) / gap, 0., 1.);
                base(j, 0) = 1 - u;
                base(j, 1) = u;
            }
            direct(0, 0) = direct(1, 1) = p.t / gap;
            direct(0, 1) = direct(1, 0) = -p.t / gap;
        } else {
            for (int j = 0; j < f; ++j)
                base(j, 0) = anti && p.t && j < 2 * g.a - 1 ? x[j + 1] / g.x[g.a] : 1;
            if (anti) direct(0, 0) = p.t * (strip ? .5 : 1.) / g.x[g.a];
        }
        if (!p.t) return;
        int pos = 0;
        auto region = [&](int start, int stop, bool left, bool right) {
            Modes m(lib, g.x, start, stop, left, right);
            int size = m.dual.rows;
            check(pos + size <= f);
            auto append = [&](Matrix &y, bool grounded) {
                Matrix block = m.admittance(lib, p.t * .5, grounded);
                for (int j = 0; j < size; ++j)
                    for (int i = 0; i < size; ++i)
                        y(i + pos, j + pos) = block(i, j);
            };
            append(even, false);
            if (!strip) append(odd, true);
            pos += size;
        };
        if (g.a) region(0, g.a, anti, true);
        if (full) region(g.b, g.d, true, true);
        region(full ? g.e : g.b, g.last(), true, false);
        check(pos == f);
    }
};

inline double dot(const Matrix &a, int u, const Matrix &b, int v) {
    double total = 0;
    for (int i = 0; i < a.rows; ++i) total += a(i, u) * b(i, v);
    return total;
}
Matrix product(const Matrix &a, const Matrix &x, double factor) {
    Matrix y(a.rows, x.cols);
    for (int k = 0; k < x.cols; ++k)
        for (int j = 0; j < a.cols; ++j) {
            double value = factor * x(j, k);
            for (int i = 0; i < a.rows; ++i) y(i, k) += a(i, j) * value;
        }
    return y;
}
void residual(double &target, double value, double scale) {
    double rel = std::abs(value) / scale;
    check(rel >= 0 && rel < 1e-7);
    target = std::max(target, rel);
}

struct Energy {
    Matrix cap;
    double substrate;
};

// Solve for mean and (lower - upper)/(2 sqrt(t)). The scaling makes the
// thin-copper limit regular. For a homogeneous symmetric stripline solve
// only the lower face and mirror its energy at the end.
Energy solve(const Lapack &lib, const Params &p, const Matrix &lo, const Matrix &hi,
             const Faces &g, bool strip, double er_lo, double wall, Result &out) {
    const int f = g.count(), n = lo.rows;
    int ports = g.direct.rows;
    const bool vertical = p.t > 0 && !strip;
    const double root = std::sqrt(p.t), side = (strip ? 1. : 2.) * wall;
    int dof = vertical ? 2 * f : f;
    Matrix h(dof, dof), rhs(dof, ports);
    for (int j = 0; j < f; ++j) {
        int b = g.free[j];
        for (int i = 0; i < f; ++i) {
            int a = g.free[i];
            double lower = er_lo * lo(a, b), upper = hi(a, b);
            double total = lower + upper;
            h(i, j) = total + side * g.even(i, j);
            if (vertical) {
                h(i, j + f) = root * (lower - upper);
                h(i + f, j + f) = p.t * (total + side * g.odd(i, j));
            }
            for (int u = 0; u < ports; ++u)
                rhs(i, u) += side * g.even(i, j) * g.base(j, u);
        }
    }
    Matrix low(n, ports), high(n, ports);
    for (int b = 0; b < n; ++b) {
        int u = g.electrode[b];
        if (u < 0) continue;
        low(b, u) = high(b, u) = 1;
        for (int i = 0; i < f; ++i) {
            int a = g.free[i];
            double lower = er_lo * lo(a, b), upper = hi(a, b);
            rhs(i, u) -= lower + upper;
            if (vertical) rhs(i + f, u) -= root * (lower - upper);
        }
    }
    char upper = 'U';
    int info = 0;
    lib.potrf(&upper, &dof, h.data(), &dof, &info);
    check(!info);
    lib.potrs(&upper, &dof, &ports, h.data(), &dof, rhs.data(), &dof, &info);
    check(!info);
    Matrix delta(f, ports), displaced(f, ports);
    for (int u = 0; u < ports; ++u) {
        for (int i = 0; i < f; ++i) {
            double d = vertical ? root * rhs(i + f, u) : 0;
            low(g.free[i], u) = rhs(i, u) + d;
            high(g.free[i], u) = rhs(i, u) - d;
            displaced(i, u) = rhs(i, u) - g.base(i, u);
            delta(i, u) = d;
        }
    }
    // Energy, terminal charges and free-node interface flux must agree.
    Matrix qlo = product(lo, low, er_lo), qhi = product(hi, high, 1.);
    Matrix qe = product(g.even, displaced, side), qo = product(g.odd, delta, side);
    Matrix cap(ports, ports), charge(ports, ports);
    for (int v = 0; v < ports; ++v) {
        for (int u = 0; u < ports; ++u) {
            cap(u, v) = dot(low, u, qlo, v) + dot(high, u, qhi, v)
                        + dot(displaced, u, qe, v) + dot(delta, u, qo, v) + wall * g.direct(u, v);
            charge(u, v) = wall * g.direct(u, v) - dot(g.base, u, qe, v);
            for (int i = 0; i < n; ++i)
                if (g.electrode[i] == u) charge(u, v) += qlo(i, v) + qhi(i, v);
            check(std::isfinite(cap(u, v)));
        }
    }
    double scale = std::min(cap(0, 0), cap(ports - 1, ports - 1));
    check(scale > 0);
    for (int v = 0; v < ports; ++v) {
        double balance = 0;
        for (int u = 0; u < ports; ++u) {
            residual(out.energy_charge_rel, cap(u, v) - charge(u, v), scale);
            residual(out.energy_charge_rel, cap(u, v) - cap(v, u), scale);
            balance += charge(u, v);
        }
        for (int i = 0; i < n; ++i) balance -= qlo(i, v) + qhi(i, v);
        if (ports == 1) {
            balance -= wall * g.direct(0, 0);
            for (int i = 0; i < f; ++i) balance -= (1 - g.base(i, 0)) * qe(i, 0);
        }
        residual(out.charge_balance_rel, balance, scale);
        for (int i = 0; i < f; ++i) {
            int a = g.free[i];
            double lower = qlo(a, v), up = qhi(a, v);
            residual(out.interface_residual_rel, lower + up + qe(i, v), scale);
            if (vertical)
                residual(out.interface_residual_rel, lower - up + qo(i, v), scale);
        }
    }
    cap.symmetrize();
    double sub = dot(low, 0, qlo, 0);
    check(sub > 0 && sub <= cap(0, 0));
    return {cap, strip ? cap(0, 0) : sub};
}

Energy vacuum_field(const Lapack &lib, const Params &p, const Matrix &lo, const Matrix &hi,
                    const Faces &g, bool strip, bool anti, Result &out) {
    if (!lib.cache) return solve(lib, p, lo, hi, g, strip, 1, 1, out);
    // Keep vacuum energy in dimensionless units. The permittivity and wall
    // material do not enter this solve, except via the vertical symmetry flag.
    int ports = g.direct.rows;
    Vec key = {VACUUM, double(ports), double(strip), double(anti), double(p.n),
               p.width_a, p.width_b, p.gap, p.t, p.h_low, p.h_high, p.extent};
    Vec data(4), cap(ports * ports);
    if (!lib.find(key, data, &cap)) {
        Result q{};
        auto energy = solve(lib, p, lo, hi, g, strip, 1, 1, q);
        data = {energy.substrate, q.charge_balance_rel, q.energy_charge_rel, q.interface_residual_rel};
        cap = energy.cap.values;
        lib.put(key, data, cap);
    }
    out.charge_balance_rel = std::max(out.charge_balance_rel, data[1]);
    out.energy_charge_rel = std::max(out.energy_charge_rel, data[2]);
    out.interface_residual_rel = std::max(out.interface_residual_rel, data[3]);
    Matrix matrix(ports, ports);
    matrix.values.swap(cap);
    return {matrix, data[0]};
}

void symmetric(const Lapack &lib, const Params &p, Result &out) {
    Grid g = mirror_grid(p);
    out.x_nodes = 2 * g.last() + 1;
    out.layered = p.layered;
    const double factor = p.eps * (p.strip ? 2 : 1) * (p.strips == 1 ? 2 : 1);
    for (int i = 0; i < p.strips; ++i) {
        Modes m(lib, g.x, 0, g.last(), i != 0, false);
        Matrix bottom = m.admittance(lib, p.h_low, true);
        Matrix top = p.strip ? Matrix(bottom.rows, bottom.rows)
                             : m.admittance(lib, p.h_high ? p.h_high : p.extent, p.h_high != 0);
        Faces faces(lib, p, g, false, i != 0, p.strip);
        auto vacuum = vacuum_field(lib, p, bottom, top, faces, p.strip, i != 0, out);
        double c0 = vacuum.cap(0, 0);
        double cap = p.er * c0, sub = p.er * vacuum.substrate;
        if (p.layered) {
            Matrix lo = m.grounded_stack(lib, p.lower);
            if (p.h_high) top = m.grounded_stack(lib, p.upper);
            auto loaded = solve(lib, p, lo, top, faces, false, 1, p.wall, out);
            cap = loaded.cap(0, 0);
            sub = p.h_high ? cap : loaded.substrate;
        } else if (!p.strip && p.er != 1) {
            auto loaded = solve(lib, p, bottom, top, faces, false, p.er, 1, out);
            cap = loaded.cap(0, 0);
            sub = loaded.substrate;
        }
        out.c0[i] = factor * c0;
        out.c[i] = factor * cap;
        out.csub[i] = factor * sub;
    }
    if (p.strips == 2) {
        for (double *a : {out.c0, out.c, out.csub}) {
            double even = a[0], odd = a[1];
            a[0] = a[3] = (even + odd) * .5;
            a[1] = a[2] = (even - odd) * .5;
        }
    }
}

void asymmetric(const Lapack &lib, const Params &p, Result &out) {
    Grid g = full_grid(p);
    out.x_nodes = 2 * g.last() + 1;
    Modes m(lib, g.x, 0, g.last(), false, false);
    Faces faces(lib, p, g, true, false, false);
    Matrix bottom = m.admittance(lib, p.h_low, true);
    Matrix top = m.admittance(lib, p.h_high ? p.h_high : p.extent, p.h_high != 0);
    auto air = vacuum_field(lib, p, bottom, top, faces, false, false, out);
    bottom = m.grounded_stack(lib, p.lower);
    if (p.h_high) top = m.grounded_stack(lib, p.upper);
    auto dielectric = solve(lib, p, bottom, top, faces, false, 1, p.wall, out);
    for (int i = 0; i < 4; ++i) {
        out.c0[i] = p.eps * air.cap.values[i];
        out.c[i] = p.eps * dielectric.cap.values[i];
    }
}
} // namespace
} // namespace pcbphys::field

extern "C" uint32_t pcbphys_field_abi(void) { return 1; }

int pcbphys::field::evaluate(const Spec &s, const Lapack &lib, Result &result) {
    using namespace pcbphys::field;
    try {
        Params p(s);
        Result out{};
        out.strips = p.strips;
        if (s.kind == PCBPHYS_FIELD_SYMMETRIC) symmetric(lib, p, out);
        else if (s.kind == PCBPHYS_FIELD_FULL) asymmetric(lib, p, out);
        else coated(lib, p, out);
        result = out;
        return PCBPHYS_FIELD_OK;
    } catch (const std::invalid_argument &) {
        return PCBPHYS_FIELD_INVALID;
    } catch (const std::bad_alloc &) {
        return PCBPHYS_FIELD_RESOURCE;
    } catch (...) {
        return PCBPHYS_FIELD_NUMERICAL;
    }
}

extern "C" int pcbphys_field_solve(const pcbphys_field_spec *s, const pcbphys_field_lapack *lib,
                                    pcbphys_field_result *result) {
    if (!s || !result || !pcbphys::field::valid(lib)) return PCBPHYS_FIELD_INVALID;
    return pcbphys::field::evaluate(*s, {*lib, nullptr, 0}, *result);
}

extern "C" int pcbphys_field_inductance(const double c0[4], const double c[4], double l[4]) {
    if (!c0 || !c || !l) return PCBPHYS_FIELD_INVALID;
    for (auto a : {c0, c}) {
        double det = a[0] * a[3] - a[1] * a[2];
        if (!(a[0] > 0 && a[3] > 0 && det > 0 && std::isfinite(det) &&
              a[1] == a[2] && a[1] <= 1e-8 * std::min(a[0], a[3])))
            return PCBPHYS_FIELD_NUMERICAL;
    }
    constexpr double speed = 299792458.;
    const double scale = (1 / (speed * speed)) / (c0[0] * c0[3] - c0[1] * c0[2]);
    const double a = c0[3] * scale, b = c0[0] * scale;
    const double mutual = c0[1] == 0 ? 0 : -c0[1] * scale;
    if (!(a > 0 && b > 0 && std::isfinite(a + b) && std::isfinite(mutual)))
        return PCBPHYS_FIELD_NUMERICAL;
    l[0] = a;
    l[1] = l[2] = mutual;
    l[3] = b;
    return PCBPHYS_FIELD_OK;
}
