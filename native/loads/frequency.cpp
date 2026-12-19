// SPDX-License-Identifier: GPL-3.0-only
#include "common.hpp"
#include <deque>
#include <utility>

namespace pcbphys::loads {
namespace {
using Network = pcbphys_loads_network;
using Curve = pcbphys_loads_curve;
using Scan = pcbphys_loads_scan;
using Point = pcbphys_loads_point;
using Interval = std::pair<double, double>;
using Matrix = std::array<std::array<Z, 4>, 4>;

void validate_grid(const double* f, std::size_t n) {
    require(f && n >= 1 && n <= max_grid, "Invalid frequency grid size");
    for (std::size_t i = 0; i < n; ++i)
        require(between(f[i], 0, 1e12) && (!i || f[i] > f[i - 1]),
                "Expected increasing finite nonnegative frequencies");
}

void validate_band(double lo, double hi) {
    require(between(lo, 0, hi) && hi <= 1e6, "Invalid receiver capacitance interval");
}

void validate(const Network& net) {
    validate_grid(net.frequency_hz, net.count);
    require(net.alpha && net.beta && net.each_ri == 6 * net.count &&
                net.reference_ohm > 0 && net.reference_ohm <= 1e6,
            "Expected three receiver network variants");
    for (std::size_t i = 0; i < net.each_ri; ++i)
        require(std::isfinite(net.alpha[i]) && std::isfinite(net.beta[i]),
                "Nonfinite receiver coefficient");
}

void validate(const Curve& curve) {
    validate_grid(curve.frequency_hz, curve.count);
    require(curve.n && curve.u && curve.v && curve.each_ri == 2 * curve.count &&
                std::isfinite(curve.field) && curve.field >= 0,
            "Invalid common capacitance curve");
    for (std::size_t i = 0; i < curve.each_ri; ++i)
        require(std::isfinite(curve.n[i]) && std::isfinite(curve.u[i]) &&
                    std::isfinite(curve.v[i]), "Nonfinite transfer coefficient");
}

// Solve (I - S Gamma) X = S by elimination with partial pivoting. All
// columns are needed for the explicit residual and the condition screen.
void terminate(const Matrix& s, const std::array<Z, 4>& gamma, Matrix& x, double* checks) {
    Matrix a;
    x = s;
    double norm = 0;
    for (int row = 0; row < 4; ++row) {
        double sum = 0;
        for (int k = 0; k < 4; ++k) {
            a[row][k] = double(row == k) - s[row][k] * gamma[k];
            sum += mag(a[row][k]);
        }
        norm = std::max(norm, sum);
    }
    const Matrix original = a;
    for (int i = 0; i < 4; ++i) {
        int pivot = i;
        for (int j = i + 1; j < 4; ++j)
            if (std::norm(a[j][i]) > std::norm(a[pivot][i])) pivot = j;
        ensure(std::norm(a[pivot][i]) > 0, "Ill-conditioned fixed terminations");
        if (pivot != i) {
            std::swap(a[i], a[pivot]);
            std::swap(x[i], x[pivot]);
        }
        for (int j = i + 1; j < 4; ++j) {
            const Z factor = a[j][i] / a[i][i];
            for (int k = i + 1; k < 4; ++k) a[j][k] -= factor * a[i][k];
            for (int k = 0; k < 4; ++k) x[j][k] -= factor * x[i][k];
        }
    }
    for (int i = 3; i >= 0; --i) {
        for (int k = 0; k < 4; ++k) {
            for (int j = i + 1; j < 4; ++j) x[i][k] -= a[i][j] * x[j][k];
            x[i][k] /= a[i][i];
            ensure(valid(x[i][k]), "Ill-conditioned fixed terminations");
        }
    }
    double inverse_norm = 0;
    for (int i = 0; i < 4; ++i) {
        double sum = 0;
        for (int k = 0; k < 4; ++k) {
            // (I - S Gamma)^(-1) = I + X Gamma.
            sum += mag(double(i == k) + x[i][k] * gamma[k]);
            Z value{};
            for (int j = 0; j < 4; ++j) value += original[i][j] * x[j][k];
            const double residual = mag(value - s[i][k]);
            ensure(residual < 1e-8, "Ill-conditioned fixed terminations");
            checks[1] = std::max(checks[1], residual);
        }
        inverse_norm = std::max(inverse_norm, sum);
    }
    const double cond = norm * inverse_norm;
    ensure(cond < 1e8, "Ill-conditioned fixed terminations");
    checks[0] = std::max(checks[0], cond);
}

void reduce(const pcbphys_loads_fixed& fixed, const double* f, std::size_t count,
            std::size_t variants, const double* s, double* alpha, double* beta, double* checks) {
    const double z = fixed.reference_ohm;
    const auto k = fixed.receiver;
    require((k == 1 || k == 3) && z > 0 && z <= 1e6 &&
                between(fixed.source_ohm, 0.1, 1e12) && between(fixed.far1_ohm, 0.1, 1e12) &&
                between(fixed.other_ohm, 0.1, 1e12) && between(fixed.far1_pf, 0, 1e6) &&
                between(fixed.other_pf, 0, 1e6), "Invalid fixed termination");
    const double launch = z / (fixed.source_ohm + z);
    checks[0] = 1;
    checks[1] = 0;
    for (std::size_t i = 0; i < count; ++i) {
        auto reflect = [&](double r, double c) {
            const Z y = z * Z(1 / r, tau * f[i] * 1e-12 * c);
            return (1.0 - y) / (1.0 + y);
        };
        std::array<Z, 4> gamma{};
        gamma[0] = (fixed.source_ohm - z) / (fixed.source_ohm + z);
        gamma[2] = reflect(fixed.far1_ohm, fixed.far1_pf);
        gamma[4 - k] = reflect(fixed.other_ohm, fixed.other_pf);
        const bool mismatched = gamma[0] != Z{} || gamma[2] != Z{} || gamma[4-k] != Z{};
        for (std::size_t variant = 0; variant < variants; ++variant) {
            const auto index = variant * count + i;
            Matrix channel, x;
            for (int row = 0; row < 4; ++row)
                for (int col = 0; col < 4; ++col) {
                    const Z value = get(s, 16 * index + 4 * row + col);
                    require(valid(value), "Nonfinite four-port matrix");
                    channel[row][col] = value;
                }
            if (mismatched) terminate(channel, gamma, x, checks);
            const auto& closed = mismatched ? x : channel;
            ensure(mag(closed[k][k]) <= 1 + 1e-8 && valid(closed[k][0] * launch),
                   "Invalid receiver driving-point reflection");
            put(alpha, index, closed[k][k]);
            put(beta, index, closed[k][0] * launch);
        }
    }
}

Point point(double f, Z h, double pf = 0, Z reflection = {}) {
    ensure(valid(h) && std::isfinite(mag(h)), "Invalid receiver voltage");
    return {mag(h), f, {h.real(), h.imag()}, pf, {reflection.real(), reflection.imag()}};
}

struct Affine {
    Z n, u, v;
    double optimum;
    Z at(double c) const { return u + c * v; }
    double where(double lo, double hi) const { return std::clamp(optimum, lo, hi); }
    double minimum(double lo, double hi) const { return mag(at(where(lo, hi))); }
};

// For two variants, H0-H1 has an affine numerator over a product of affine
// denominators. Bound its magnitude on 16 closed intervals, computing the
// two separate denominator minima at their respective vertices.
void spread(const std::array<Affine, 3>& line, double lo, double hi, Scan& result) {
    const int pieces = lo == hi ? 1 : 16;
    const double step = (hi - lo) / pieces;
    std::array<double, 3> previous{}, minima{};
    std::array<double, 2> left{}, worst{};
    const auto endpoint = [&](double c) {
        std::array<Z, 3> d;
        for (int j = 0; j < 3; ++j) d[j] = line[j].at(c);
        return d;
    };
    const auto numerator = [&](const std::array<Z, 3>& d, int j) {
        return std::norm(line[0].n * d[j] - line[j].n * d[0]);
    };
    const auto start = endpoint(lo);
    for (int j = 0; j < 3; ++j) previous[j] = std::norm(start[j]);
    for (int j = 1; j < 3; ++j) left[j-1] = numerator(start, j);
    double x = lo;
    for (int k = 1; k <= pieces; ++k) {
        const double y = k == pieces ? hi : lo + step * k;
        const auto end = endpoint(y);
        // Every quadratic minimum is at one of the two endpoints unless
        // the single vertex lies in this cell. Reuse shared cell edges and
        // compare squared errors before taking the two square roots.
        for (int j = 0; j < 3; ++j) {
            const double next = std::norm(end[j]);
            const double t = line[j].optimum;
            minima[j] = x < t && t < y ? std::norm(line[j].at(t)) : std::min(previous[j], next);
            previous[j] = next;
        }
        for (int j = 1; j < 3; ++j) {
            const double right = numerator(end, j);
            const double error = std::max(left[j-1], right) / (minima[0] * minima[j]);
            ensure(std::isfinite(error), "Nonfinite receiver field perturbation");
            worst[j-1] = std::max(worst[j-1], error);
            left[j-1] = right;
        }
        x = y;
    }
    result.mesh = std::max(result.mesh, std::sqrt(worst[0]));
    result.extent = std::max(result.extent, std::sqrt(worst[1]));
}

void parallel_rc(const Network& net, double r, double lo, double hi, double* curve, Scan& out) {
    require(r == 0 || between(r, 0.1, 1e12), "Invalid receiver resistance");
    validate_band(lo, hi);
    const double y = r ? net.reference_ohm / r : 0;
    const auto n = net.count;
    double midpoint = 0;
    out.margin = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i) {
        const double f = net.frequency_hz[i];
        const Z w(0, net.reference_ohm * tau * f * 1e-12);
        const double denominator = mag(1.0 + y + w * hi);
        std::array<Affine, 3> line;
        for (std::size_t j = 0; j < 3; ++j) {
            const auto ix = j * n + i;
            const Z a = get(net.alpha, ix), b = get(net.beta, ix);
            const Z u = 1.0 - a + (1.0 + a) * y, v = (1.0 + a) * w;
            line[j] = {2.0 * b, u, v, vertex(u, v)};
            const double margin = line[j].minimum(lo, hi) / denominator;
            ensure(std::isfinite(margin) && margin > 1e-7, "Receiver termination too close to a pole");
            out.margin = std::min(out.margin, margin);
        }
        const auto& a = line[0];
        spread(line, lo, hi, out);
        put(curve, i, a.n);
        put(curve, n + i, a.u);
        put(curve, 2 * n + i, a.v);
        const double c = a.where(lo, hi);
        const auto peak = point(f, a.n / a.at(c), c);
        if (i % 2) {
            midpoint = std::max(midpoint, peak.peak);
        } else {
            const auto low = point(f, a.n / a.at(lo), lo);
            const auto high = point(f, a.n / a.at(hi), hi);
            if (!i || peak.peak > out.worst.peak) out.worst = peak;
            if (!i || low.peak > out.low.peak) out.low = low;
            if (!i || high.peak > out.high.peak) out.high = high;
        }
    }
    out.midpoint_increase = std::max(0., midpoint - out.worst.peak);
}

void passive(const Network& net, double rho, Scan& out) {
    require(between(rho, 0, 1), "Invalid reflection radius");
    double midpoint = 0;
    out.margin = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < net.count; ++i) {
        const double f = net.frequency_hz[i];
        const Z a = get(net.alpha, i), b = get(net.beta, i);
        const double x = rho * mag(a), gap = 1 - x;
        ensure(gap > 1e-7, "Receiver termination too close to a pole");
        out.margin = std::min(out.margin, gap);
        for (std::size_t j = 1; j < 3; ++j) {
            const auto ix = j * net.count + i;
            const Z aj = get(net.alpha, ix), bj = get(net.beta, ix);
            const double gj = 1 - rho * mag(aj);
            ensure(gj > 1e-7, "Receiver termination too close to a pole");
            out.margin = std::min(out.margin, gj);
            const double error = (1 + rho) * (mag(bj - b) + rho * mag(bj * a - b * aj)) / (gap * gj);
            ensure(std::isfinite(error), "Nonfinite receiver field perturbation");
            double& value = j == 1 ? out.mesh : out.extent;
            value = std::max(value, error);
        }
        // Map the allowed load reflection disk through (1+g)/(1-a*g).
        const double denom = gap * (1 + x);
        const Z centre = (1.0 + rho * rho * std::conj(a)) / denom;
        const double radius = rho * mag(1.0 + a) / denom;
        const double maximum = mag(b) * (mag(centre) + radius);
        ensure(std::isfinite(maximum), "Nonfinite receiver magnitude");
        if (i % 2) {
            midpoint = std::max(midpoint, maximum);
            continue;
        }
        const auto matched = point(f, b);
        if (!i || matched.peak > out.low.peak) out.low = matched;
        if (i && maximum <= out.worst.peak) continue;
        Z reflection{};
        if (rho && b != Z{} && 1.0 + a != Z{}) {
            const Z unit = (centre / mag(centre)) * (std::conj(1.0 + a) / mag(1.0 + a));
            reflection = rho * (rho * std::conj(a) + unit) / (1.0 + rho * a * unit);
            ensure(std::abs(mag(reflection) - rho) <= 1e-7, "Unresolved load witness");
            if (mag(reflection)) reflection = rho * (reflection / mag(reflection));
        }
        const Z h = b * (1.0 + reflection) / (1.0 - a * reflection);
        ensure(std::abs(mag(h) - maximum) <= 1e-9 * std::max(1.0, maximum),
               "Receiver witness disagrees with disk maximum");
        out.worst = point(f, h, 0, reflection);
        out.worst.peak = maximum;
    }
    out.midpoint_increase = std::max(0., midpoint - out.worst.peak);
}

// For one common receiver C use the largest lower bound over reported
// frequencies and the largest upper bound including interleaved midpoints.
Interval window(const Curve& curve, double lo, double hi, Point* at_left = nullptr) {
    double low = 0, high = 0;
    for (std::size_t i = 0; i < curve.count; ++i) {
        const Z n = get(curve.n, i), u = get(curve.u, i), v = get(curve.v, i);
        const double den = closest(u, v, lo, hi);
        ensure(den > 0 && std::isfinite(den), "Receiver termination too close to a pole");
        const double numerator = mag(n);
        high = std::max(high, numerator / den);
        if (i % 2 == 0) {
            const Z left = u + lo * v, right = u + hi * v;
            low = std::max(low, numerator / std::max(mag(left), mag(right)));
            if (at_left) {
                const auto value = point(curve.frequency_hz[i], n / left, lo);
                if (!i || value.peak > at_left->peak) *at_left = value;
            }
        }
    }
    const double safety = curve.field + 128 * std::numeric_limits<double>::epsilon() * std::max(1., high);
    ensure(std::isfinite(high + safety), "Nonfinite common capacitance enclosure");
    return {std::max(0., low - safety), high + safety};
}

int sign(Interval band) {
    return band.second < 0 ? -1 : (band.first > 0 ? 1 : 0);
}

void compare_rc(const Curve& left, const Curve& right, double lo, double hi,
                std::uint32_t budget, pcbphys_loads_pair& result) {
    const auto band = [&](double a, double b) {
        const auto x = window(left, a, b), y = window(right, a, b);
        return Interval(y.first - x.second, y.second - x.first);
    };
    const auto seen = [&](int direction) {
        return result.witness_count && (result.witnesses[0].sign == direction ||
                                        result.witness_count == 2);
    };
    const auto probe = [&](double c) {
        const auto delta = band(c, c);
        const int direction = sign(delta);
        if (!direction || seen(direction)) return;
        auto& witness = result.witnesses[result.witness_count++];
        window(left, c, c, &witness.baseline);
        window(right, c, c, &witness.candidate);
        witness.lower = delta.first;
        witness.upper = delta.second;
        witness.sign = direction;
    };
    std::deque<Interval> pending;
    const auto identical = [&](const double* a, const double* b) {
        return std::equal(a, a + left.each_ri, b);
    };
    if (identical(left.n, right.n) && identical(left.u, right.u) && identical(left.v, right.v))
        ++result.unresolved;
    else
        pending.emplace_back(lo, hi);
    probe(lo);
    if (lo != hi) {
        probe(hi);
        probe((lo + hi) / 2);
    }
    int proven = 0;
    while (!pending.empty() && result.checked < budget && result.witness_count < 2) {
        const auto [a, b] = pending.front();
        pending.pop_front();
        ++result.checked;
        const auto delta = band(a, b);
        const int direction = sign(delta);
        const double mid = (a + b) / 2;
        if (direction) {
            if (!result.resolved) {
                proven = direction;
                result.lower = delta.first;
                result.upper = delta.second;
            } else {
                result.lower = std::min(result.lower, delta.first);
                result.upper = std::max(result.upper, delta.second);
                if (proven != direction) proven = 0;
            }
            ++result.resolved;
            if (!seen(direction)) probe(mid);
        } else {
            probe(mid);
            if (!(a < mid && mid < b)) ++result.unresolved;
            else {
                pending.emplace_back(a, mid);
                pending.emplace_back(mid, b);
            }
        }
    }
    result.unresolved += static_cast<std::uint32_t>(pending.size());
    if (result.witness_count < 2 && !result.unresolved && result.resolved) {
        ensure(proven && seen(proven), "Inconsistent capacitor interval coverage");
        result.sign = proven;
    }
}

struct Parameter {
    Z a;
    double beta, ea, db;
};

Parameter parameter(const Network& net, double rho, std::size_t i) {
    const auto a = get(net.alpha, i), b = get(net.beta, i);
    const double scale = 1 - rho * mag(a);
    ensure(scale > 1e-7, "Near pole on passive disk");
    const auto delta = [&](const double* e, Z x) {
        return mag(get(e, net.count + i) - x) + mag(get(e, 2 * net.count + i) - x) + 1e-12;
    };
    return {a, mag(b), rho * delta(net.alpha, a) / scale, delta(net.beta, b)};
}

void bound(double hz, const Parameter& x, const Parameter& y, double rho, pcbphys_loads_factor& out) {
    if (x.beta <= x.db || y.ea >= 1) {
        ++out.unresolved;
        return;
    }
    // The common (1+Gamma) factor cancels, allowing a short to tie.
    const double top = mag(1.0 - rho * rho * x.a * std::conj(y.a)) + rho * mag(y.a - x.a);
    const double q = rho * mag(y.a);
    const double maximum = top / ((1 - q) * (1 + q));
    const double upper = maximum * ((y.beta + y.db) / (x.beta - x.db)) * ((1 + x.ea) / (1 - y.ea));
    const double nominal = maximum * (y.beta / x.beta);
    ensure(std::isfinite(upper) && upper >= nominal - 1e-12, "Invalid transfer multiplier");
    if (!out.critical_hz || upper > out.upper) {
        out.critical_hz = hz;
        out.upper = upper;
    }
    out.nominal = std::max(out.nominal, nominal);
}

void compare_disk(const Network& left, const Network& right, double rho, pcbphys_loads_dominance& out) {
    require(between(rho, 0, 1), "Invalid reflection radius");
    for (std::size_t i = 0; i < left.count; ++i) {
        const double f = left.frequency_hz[i];
        if (f == 0) {
            out.dc_tie = 1;
            for (std::size_t j = 0; j < 3; ++j)
                ensure(mag(get(left.beta, j * left.count)) <= 1e-10 &&
                       mag(get(right.beta, j * left.count)) <= 1e-10,
                       "Unexpected galvanic response between line nets");
            continue;
        }
        ++out.positive;
        const auto a = parameter(left, rho, i), b = parameter(right, rho, i);
        bound(f, a, b, rho, out.forward);
        bound(f, b, a, rho, out.reverse);
    }
    require(out.positive > 0, "At least one positive frequency is required");
    if (!out.forward.unresolved && out.forward.upper < 1) out.sign = -1;
    else if (!out.reverse.unresolved && out.reverse.upper < 1) out.sign = 1;
}

}  // namespace
}  // namespace pcbphys::loads

using namespace pcbphys::loads;

extern "C" uint32_t pcbphys_loads_abi(void) { return 1; }

extern "C" int pcbphys_loads_reduce(
    const pcbphys_loads_fixed* fixed, const double* f, size_t count, size_t variants,
    const double* s, size_t s_ri, double* alpha, double* beta, size_t each_ri, double* checks,
    char* detail, size_t detail_size) {
    return checked([&] {
        require(fixed && s && alpha && beta && checks && variants >= 1 && variants <= 128 &&
                    count >= 1 && count <= max_grid && each_ri == 2 * variants * count &&
                    s_ri == 16 * each_ri, "Invalid fixed network dimensions");
        validate_grid(f, count);
        reduce(*fixed, f, count, variants, s, alpha, beta, checks);
    }, detail, detail_size);
}

extern "C" int pcbphys_loads_rc(
    const pcbphys_loads_network* input, double r, double lo, double hi, double* curve,
    size_t curve_ri, pcbphys_loads_scan* out, char* detail, size_t detail_size) {
    return checked([&] {
        require(input && curve && out, "Missing RC input or output");
        validate(*input);
        require(curve_ri == 6 * input->count, "Invalid RC output dimensions");
        *out = {};
        parallel_rc(*input, r, lo, hi, curve, *out);
    }, detail, detail_size);
}

extern "C" int pcbphys_loads_disk(const pcbphys_loads_network* input, double rho,
                                   pcbphys_loads_scan* out, char* detail, size_t detail_size) {
    return checked([&] {
        require(input && out, "Missing disk input or output");
        validate(*input);
        *out = {};
        passive(*input, rho, *out);
    }, detail, detail_size);
}

extern "C" int pcbphys_loads_window(
    const pcbphys_loads_curve* curve, double lo, double hi, double* bounds, pcbphys_loads_point* out,
    char* detail, size_t detail_size) {
    return checked([&] {
        require(curve && bounds && out, "Missing RC input or output");
        validate(*curve);
        validate_band(lo, hi);
        const auto result = window(*curve, lo, hi, out);
        bounds[0] = result.first;
        bounds[1] = result.second;
    }, detail, detail_size);
}

extern "C" int pcbphys_loads_compare_rc(
    const pcbphys_loads_curve* left, const pcbphys_loads_curve* right,
    double lo, double hi, uint32_t budget, pcbphys_loads_pair* out,
    char* detail, size_t detail_size) {
    return checked([&] {
        require(left && right && out && budget && budget <= 4095, "Invalid RC comparison");
        validate(*left);
        validate(*right);
        validate_band(lo, hi);
        require(left->count == right->count &&
                std::equal(left->frequency_hz, left->frequency_hz + left->count, right->frequency_hz),
                "Common frequency grid required");
        *out = {};
        compare_rc(*left, *right, lo, hi, budget, *out);
    }, detail, detail_size);
}

extern "C" int pcbphys_loads_compare_disk(
    const pcbphys_loads_network* left, const pcbphys_loads_network* right, double rho,
    pcbphys_loads_dominance* out, char* detail, size_t detail_size) {
    return checked([&] {
        require(left && right && out, "Missing passive comparison inputs");
        validate(*left);
        validate(*right);
        require(left->count == right->count && left->reference_ohm == right->reference_ohm &&
                std::equal(left->frequency_hz, left->frequency_hz + left->count, right->frequency_hz),
                "Common frequency grid and reference required");
        *out = {};
        compare_disk(*left, *right, rho, *out);
    }, detail, detail_size);
}
