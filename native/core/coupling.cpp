// SPDX-License-Identifier: GPL-3.0-only
#include "coupling.hpp"
#include <algorithm>
#include <cmath>
#include <iterator>

namespace pcbphys::core {
namespace {
using C = std::complex<double>;
using V = std::array<C, 2>;
constexpr double tau = 6.283185307179586476925286766559;

void require(bool ok, const char* text) {
    if (!ok) throw std::invalid_argument(text);
}
void valid(bool ok, const char* text) {
    if (!ok) throw std::domain_error(text);
}

struct Block {
    C a, b, c, d;
    Block operator+(const Block& r) const { return {a+r.a, b+r.b, c+r.c, d+r.d}; }
    Block operator-(const Block& r) const { return {a-r.a, b-r.b, c-r.c, d-r.d}; }
    Block operator*(const Block& r) const {
        return {a*r.a+b*r.c, a*r.b+b*r.d, c*r.a+d*r.c, c*r.b+d*r.d};
    }
    Block half() const { return {a*0.5, b*0.5, c*0.5, d*0.5}; }
    Block phases(C x, C y) const { return {a*x, b*y, c*x, d*y}; }
    Block inverse() const {
        const auto det = a*d - b*c;
        const double scale = std::max({1.0, std::norm(a), std::norm(b), std::norm(c), std::norm(d)});
        valid(std::abs(det) >= 1e-12 * scale, "Ill-conditioned scattering connection");
        const auto s = 1.0 / det;
        return {d*s, -b*s, -c*s, a*s};
    }
};

Matrix4 pack(const Block& r, const Block& t, const Block& u, const Block& v) {
    return {r.a, r.b, t.a, t.b, r.c, r.d, t.c, t.d, u.a, u.b, v.a, v.b, u.c, u.d, v.c, v.d};
}
Block extract(const Matrix4& s, unsigned idx) {
    return {s[idx], s[idx+1], s[idx+4], s[idx+5]};
}
void finite(const Matrix4& out) {
    for (auto x : out) valid(std::isfinite(x.real()) && std::isfinite(x.imag()), "Nonfinite S matrix");
}

struct Prepared {
    Block p, n;
    double s0, s1;
    explicit Prepared(const Pair& m) {
        const auto* v = m.voltage;
        const auto* i = m.current;
        const Block t{v[0], v[1], v[2], v[3]}, u{i[0], i[1], i[2], i[3]};
        p = (t + u).half();
        n = (t - u).half();
        s0 = m.seconds[0];
        s1 = m.seconds[1];
    }
    // Same/opposite excitation at the two ends yields two 2x2 systems.
    Matrix4 at(double omega) const {
        const C x = std::polar(1.0, -omega * s0), y = std::polar(1.0, -omega * s1);
        const auto pe = p.phases(x, y), ne = n.phases(x, y);
        const auto a = (n + pe) * (p + ne).inverse(), b = (n - pe) * (p - ne).inverse();
        const auto r = (a + b).half(), t = (a - b).half();
        return pack(r, t, t, r);
    }
};

Matrix4 join(const Matrix4& left, const Matrix4& right) {
    const auto aa = extract(left, 0), ab = extract(left, 2), ba = extract(left, 8), bb = extract(left, 10);
    const auto cc = extract(right, 0), cd = extract(right, 2), dc = extract(right, 8), dd = extract(right, 10);
    const auto inv = (Block{1., 0., 0., 1.} - bb * cc).inverse();
    const auto x = inv * ba, y = inv * (bb * cd);
    return pack(aa + ab * (cc * x), ab * (cd + cc * y), dc * x, dd + dc * y);
}

template<std::size_t N>
bool eq(const double (&x)[N], const double (&y)[N]) {
    return std::equal(std::begin(x), std::end(x), std::begin(y));
}
bool equal(const Pair& a, const Pair& b) {
    return eq(a.voltage, b.voltage) && eq(a.current, b.current) && eq(a.seconds, b.seconds)
        && eq(a.l, b.l) && eq(a.cap, b.cap) && a.length_m == b.length_m;
}

void validate(const Pairs& chain, const std::vector<double>& hz) {
    require(!chain.empty() && chain.size() <= 128 && !hz.empty() && hz.size() <= 65536,
            "Invalid section or frequency count");
    for (double f : hz) require(f >= 0 && f <= 1e12, "Invalid sweep frequency");
    for (const auto& m : chain) {
        require(m.length_m >= 0 && m.length_m <= 100 &&
                m.seconds[0] >= 0 && m.seconds[1] >= 0 &&
                std::isfinite(m.seconds[0] + m.seconds[1]), "Invalid flight times");
        for (unsigned j = 0; j < 4; ++j)
            require(std::isfinite(m.voltage[j]) && std::isfinite(m.current[j]) &&
                    std::isfinite(m.l[j]) && std::isfinite(m.cap[j]), "Nonfinite line mode");
        for (unsigned i = 0; i < 2; ++i)
            for (unsigned j = 0; j < 2; ++j) {
                const double unit = m.voltage[i] * m.current[j] + m.voltage[2+i] * m.current[2+j];
                valid(std::abs(unit - (i == j ? 1 : 0)) < 1e-8, "Nondual modal basis");
            }
    }
}

struct State {
    V voltage{}, current{};
};
State launch(const Matrix4& s, unsigned port, bool far) {
    State a;
    for (unsigned k = 0; k < 2; ++k) {
        const unsigned row = k + (far ? 2 : 0);
        const double incident = row == port ? 1.0 : 0.0;
        const C reflected = s[4*row+port];
        a.voltage[k] = incident + reflected;
        a.current[k] = far ? reflected - incident : incident - reflected;
    }
    return a;
}

struct Waves {
    std::array<C, 4> voltage{}, current{};
    std::array<double, 4> angle{};
    // Propagate both lines; retain just the driven conductor needed for
    // each bilinear energy term. Positive current points toward the far end.
    Waves(const Pair& m, State& input, double omega, unsigned conductor) {
        State output;
        for (unsigned j = 0; j < 2; ++j) {
            const C a = input.voltage[0] * m.current[j] + input.voltage[1] * m.current[2+j];
            const C b = input.current[0] * m.voltage[j] + input.current[1] * m.voltage[2+j];
            for (unsigned dir = 0; dir < 2; ++dir) {
                const unsigned k = 2*dir + j;
                const double sign = dir ? -1.0 : 1.0;
                const C amp = (a + sign * b) * 0.5;
                angle[k] = sign * omega * m.seconds[j];
                const C phase = std::polar(1.0, -angle[k]);
                for (unsigned i = 0; i < 2; ++i) {
                    const C v = m.voltage[2*i+j] * amp;
                    const C u = sign * m.current[2*i+j] * amp;
                    if (i == conductor) {
                        voltage[k] = v;
                        current[k] = u;
                    }
                    output.voltage[i] += v * phase;
                    output.current[i] += u * phase;
                }
            }
        }
        input = output;
    }
};

double distance(const State& a, const State& b) {
    return std::max({std::abs(a.voltage[0] - b.voltage[0]), std::abs(a.voltage[1] - b.voltage[1]),
                     std::abs(a.current[0] - b.current[0]), std::abs(a.current[1] - b.current[1])});
}
} // namespace

Pair modes(const std::array<double,4>& ind, const std::array<double,4>& cap,
           double first, double second, double ref, double er, bool paired, bool diagonal) {
    require(ref >= 0.1 && ref <= 1e5 && er >= 1 && er <= 30 &&
            first >= 0 && first <= 1e5 && second >= 0 && second <= 1e5 && first + second > 0 &&
            (!paired || first == second), "Invalid line or material parameters");
    Pair m{};
    m.length_m = paired ? first * 1e-3 : 0;
    for (unsigned i = 0; i < 4; ++i) {
        require(std::isfinite(ind[i]) && std::isfinite(cap[i]), "Nonfinite L/C matrix");
        if ((paired && !diagonal) || i == 0 || i == 3) {
            m.l[i] = ind[i] / ref;
            m.cap[i] = cap[i] * ref;
        }
    }
    for (const double* matrix : {m.l, m.cap}) {
        const double product = matrix[0]*matrix[3];
        valid(matrix[0] > 0 && matrix[3] > 0 && product > matrix[1]*matrix[2] &&
              std::abs(matrix[2] - matrix[1]) < 1e-10 * std::sqrt(product),
              "Nonpositive or asymmetric L/C matrix");
    }
    double q[2]{};
    auto* v = m.voltage;
    auto* u = m.current;
    if (!paired || diagonal) {
        for (unsigned j = 0; j < 2; ++j) {
            q[j] = std::sqrt(m.l[3*j] * m.cap[3*j]);
            v[3*j] = std::sqrt(m.l[3*j] / q[j]);
            u[3*j] = 1 / v[3*j];
        }
    } else {
        // Whiten L=B B^T. Orthogonally diagonalize B^T C B. This
        // representation remains valid for repeated propagation speeds.
        const double x = std::sqrt(m.l[0]), y = m.l[2]/x, z = std::sqrt(m.l[3] - y*y);
        const double a = x*(m.cap[0]*x + m.cap[1]*y) + y*(m.cap[2]*x + m.cap[3]*y);
        const double b = z*(m.cap[2]*x + m.cap[3]*y), d = z*z*m.cap[3];
        const double angle = 0.5 * std::atan2(2*b, a-d);
        const double cs = std::cos(angle), sn = std::sin(angle);
        const double large = 0.5*(a + d + std::hypot(a-d, 2*b));
        const double small = (a*d - b*b) / large;
        valid(small > 0 && std::isfinite(large), "Nonpositive squared slowness");
        q[0] = std::sqrt(small);
        q[1] = std::sqrt(large);
        v[0] = -x*sn / std::sqrt(q[0]);
        v[1] = x*cs / std::sqrt(q[1]);
        v[2] = (-y*sn + z*cs) / std::sqrt(q[0]);
        v[3] = (y*cs + z*sn) / std::sqrt(q[1]);
        const double det = v[0]*v[3] - v[1]*v[2];
        u[0] = v[3]/det; u[1] = -v[2]/det; u[2] = -v[1]/det; u[3] = v[0]/det;
    }
    for (unsigned j = 0; j < 2; ++j) {
        const double n = 299792458.0 * q[j];
        valid(std::isfinite(n) && n > 0 &&
              (diagonal || (n >= 1 - 1e-7 && n <= std::sqrt(er) * (1 + 1e-7))),
              "Effective permittivity outside the physical range");
        m.seconds[j] = q[j] * (j == 0 ? first : second) * 1e-3;
    }
    return m;
}

FourPorts scatter(const Pairs& chain, const std::vector<double>& hz) {
    validate(chain, hz);
    FourPorts out(hz.size());
    for (std::size_t j = 0; j < chain.size(); ++j) {
        const Prepared p(chain[j]);
        for (std::size_t k = 0; k < hz.size(); ++k) {
            const auto next = p.at(tau * hz[k]);
            out[k] = j ? join(out[k], next) : next;
        }
    }
    for (const auto& value : out) finite(value);
    return out;
}

const FourPorts& update(CouplingSession& session, const Pairs& chain, const std::vector<double>& hz) {
    validate(chain, hz);
    auto leaf = [&](const Pair& m) { return scatter({m}, hz); };
    auto combine = [](const Matrix4& x, const Matrix4& y) {
        const auto z = join(x, y);
        finite(z);
        return z;
    };
    return session.evaluate(chain, hz, {}, equal, leaf, combine, [&] { return scatter(chain, hz); });
}

Attribution decompose(const Pairs& chain, const Pairs& diagonal, const std::vector<double>& hz,
                      const FourPorts& s, const std::vector<unsigned>& ports) {
    require(chain.size() == diagonal.size() && hz.size() == ports.size() && s.size() == hz.size() &&
            hz.size() <= 65536 && chain.size() <= 128 && hz.size()*chain.size() <= 1048576,
            "Invalid attribution dimensions");
    validate(chain, hz);
    const auto aux = scatter(diagonal, hz);
    Attribution result;
    result.terms.resize(chain.size() * hz.size());
    for (std::size_t k = 0; k < hz.size(); ++k) {
        const unsigned port = ports[k];
        require(port == 1 || port == 3, "Invalid receiving port");
        finite(s[k]);
        State v = launch(s[k], 0, false), u = launch(aux[k], port, false);
        const double w = tau * hz[k];
        C sum{};
        for (std::size_t i = 0; i < chain.size(); ++i) {
            const Pair& m = chain[i];
            const Waves primary(m, v, w, 0), test(diagonal[i], u, w, 1);
            if (m.length_m == 0) continue;
            C electric{}, magnetic{};
            for (unsigned a = 0; a < 4; ++a)
                for (unsigned b = 0; b < 4; ++b) {
                    const auto h = (primary.angle[a] + test.angle[b]) * 0.5;
                    const C weight = h == 0 ? C(1.0) : std::polar(1.0, -h) * (std::sin(h) / h);
                    electric += weight * primary.voltage[a] * test.voltage[b];
                    magnetic += weight * primary.current[a] * test.current[b];
                }
            const C scale(0, 0.5 * w * m.length_m);
            auto& term = result.terms[i*hz.size() + k];
            term = {-scale * m.cap[2] * electric, scale * m.l[2] * magnetic};
            sum += term[0] + term[1];
        }
        const double residual = std::abs(sum - s[k][4*port]);
        const double boundary = std::max(distance(v, launch(s[k], 0, true)),
                                         distance(u, launch(aux[k], port, true)));
        valid(residual < 2e-9 && boundary < 1e-8, "Attribution does not reconstruct the network");
        result.residual = std::max(result.residual, residual);
        result.boundary = std::max(result.boundary, boundary);
    }
    return result;
}
} // namespace pcbphys::core
