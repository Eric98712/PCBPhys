// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys_transients.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>

namespace {
constexpr double pi = 3.14159265358979323846;
constexpr double c = 299792458.0;
constexpr double eta = 376.730313668;
constexpr size_t max_ports = 32;

bool bounded(const double* a, size_t n, double limit) {
    if (!a) return false;
    for (size_t i = 0; i < n; ++i)
        if (!std::isfinite(a[i]) || std::abs(a[i]) > limit) return false;
    return true;
}

// Pivot on the largest diagonal of each Schur complement. A zero block
// is allowed (e.g. fully shared return), a zero pivot with coupling is not.
bool passive(const double* a, size_t n) {
    if (!bounded(a, n*n, 1e9)) return false;
    double x[max_ports][max_ports]{}, scale = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            x[i][j] = a[i*n+j];
            if (x[i][j] != a[j*n+i]) return false;
        }
        if (x[i][i] < 0) return false;
        scale = std::max(scale, x[i][i]);
    }
    const double tol = scale * 1e-12;
    for (size_t i = 0; i < n; ++i) {
        size_t p = i;
        for (size_t j = i+1; j < n; ++j)
            if (x[j][j] > x[p][p]) p = j;
        if (x[p][p] <= tol) {
            for (size_t j = i; j < n; ++j)
                for (size_t k = i; k < n; ++k)
                    if (std::abs(x[j][k]) > tol) return false;
            return true;
        }
        for (size_t j = i; j < n; ++j) std::swap(x[i][j], x[p][j]);
        for (size_t j = i; j < n; ++j) std::swap(x[j][i], x[j][p]);
        for (size_t j = i+1; j < n; ++j)
            for (size_t k = i+1; k < n; ++k)
                x[j][k] -= (x[j][i]/x[i][i])*x[i][k];
    }
    return true;
}

void extrema(const double* a, double* out) {
    out[0] = out[2] = a[0];
    out[1] = out[3] = 0;
    auto add = [&](double x) {
        if (!(x > 0 && x <= 1)) return;
        const double y = ((a[3]*x + a[2])*x + a[1])*x + a[0];
        if (y < out[0] || (y == out[0] && x < out[1])) { out[0] = y; out[1] = x; }
        if (y > out[2] || (y == out[2] && x < out[3])) { out[2] = y; out[3] = x; }
    };
    add(1);
    const double b = 3*a[3], d = 2*a[2], e = a[1], disc = d*d-4*b*e;
    if (b == 0) {
        if (d != 0) add(-e/d);
    } else if (disc >= 0) {
        const double q = -0.5*(d + std::copysign(std::sqrt(disc), d));
        add(q/b);
        if (q != 0) add(e/q);
    }
}
} // namespace

extern "C" uint32_t pcbphys_transients_abi() { return 1; }

namespace {
// Integrals of P_j(2u-1) exp(-2ixu) use spherical Bessel functions.
// Use the convergent series near zero to avoid unstable upward recurrence.
std::array<double,4> spherical(double x) {
    std::array<double,4> j{};
    if (x < 2.) {
        double power = 1;
        for (int n = 0; n < 4; ++n) {
            double term = power, sum = term;
            for (int m = 1; m <= 18; ++m) {
                term *= -x*x / (2*m*(2*n+2*m+1));
                sum += term;
                if (std::abs(term) <= std::abs(sum)*1e-17) break;
            }
            j[n] = sum;
            power *= x/(2*n+3);
        }
    } else {
        j[0] = std::sin(x)/x;
        j[1] = (j[0]-std::cos(x))/x;
        j[2] = 3*j[1]/x-j[0];
        j[3] = 5*j[2]/x-j[1];
    }
    return j;
}
} // namespace

extern "C" int pcbphys_transients_spectrum(
    size_t m, const double* t, size_t knots, const double* a, size_t na,
    const uint32_t* order, size_t nf, double* out, size_t count) {
    if (!m || m > 4096 || knots != m+1 || na != 4*m || !nf || nf > 1024 ||
        !bounded(t,knots,1e12) || t[0] != 0 || !bounded(a,na,1e9) ||
        !order || !out || count != 2*nf) return 1;
    for (size_t i = 0; i < m; ++i) if (t[i+1] <= t[i]) return 1;
    for (size_t h = 0; h < nf; ++h) {
        if (order[h]==0 || order[h]>1000000) return 1;
        const double omega = pi*order[h];
        std::complex<double> sum{};
        for (size_t i = 0; i < m; ++i) {
            const double* p = a + 4*i;
            const double width = (t[i+1]-t[i])/t[m];
            const auto b = spherical(omega*width);
            const double p0 = p[0]+p[1]/2+p[2]/3+p[3]/4;
            const double p1 = (p[1]+p[2])/2+0.45*p[3];
            const double p2 = p[2]/6+p[3]/4, p3 = p[3]/20;
            const auto j = std::complex<double>(b[0]*p0-b[2]*p2,b[3]*p3-b[1]*p1);
            sum += std::polar(width,-omega*((t[i+1]+t[i])/t[m]))*j;
        }
        out[2*h] = std::sqrt(2.)*sum.real();
        out[2*h+1] = std::sqrt(2.)*sum.imag();
    }
    return bounded(out,count,1e12) ? 0 : 2;
}

extern "C" int pcbphys_transients_impedance(
    uint32_t kind, double r, double l, double cap,
    const double* hz, size_t n, double* z, size_t count) {
    if (kind > 3 || !n || n > 65536 || count != 2*n || !z || !bounded(hz,n,1e12) ||
        !(r > 0 && r <= 1e12 && l >= 0 && l <= 1 && cap >= 0 && cap <= 100) ||
        ((kind == 0 || kind == 3) && l != 0) || ((kind >= 2) != (cap > 0))) return 1;
    for (size_t j = 0; j < n; ++j) {
        if (hz[j] < 0 || (kind == 2 && hz[j] == 0)) return 1;
        const double w = 2*pi*hz[j];
        std::complex<double> v(r,w*l);
        if (kind == 2) v -= std::complex<double>(0,1/(w*cap));
        if (kind == 3) v = r/std::complex<double>(1,w*r*cap);
        if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) return 2;
        z[2*j] = v.real();
        z[2*j+1] = v.imag();
    }
    return 0;
}

extern "C" int pcbphys_transients_bounce(
    size_t n, size_t intervals, const double* r, const double* l, size_t nn,
    const double* dt, size_t ndt, const double* amps, size_t na,
    double* v, size_t nv, double* peaks, size_t np) {
    if (!n || n > max_ports || !intervals || intervals > 4096 ||
        nn != n*n || ndt != intervals || na != 4*n*intervals || nv != na ||
        np != na || !v || !peaks || !bounded(dt, ndt, 1e12) ||
        !bounded(amps, na, 1e9) || !passive(r, n) || !passive(l, n)) return 1;
    for (size_t i = 0; i < intervals; ++i) {
        if (dt[i] < 1e-9) return 1;
        for (size_t p = 0; p < n; ++p) {
            const size_t at = 4*(i*n+p);
            double* y = v + at;
            std::fill_n(y, 4, 0.0);
            for (size_t j = 0; j < n; ++j) {
                const double* x = amps + 4*(i*n+j);
                const double m = 1000*l[p*n+j]/dt[i];
                for (int k = 0; k < 4; ++k) {
                    y[k] += r[p*n+j]*x[k];
                    if (k) y[k-1] += m*k*x[k];
                }
            }
            if (!bounded(y, 4, 1e35)) return 2;
            extrema(y, peaks + at);
        }
    }
    return 0;
}

extern "C" int pcbphys_transients_radiation(
    size_t n, const double* xyz, size_t nx, const double* observer, size_t no,
    const double* hz, size_t nf, double* field, size_t nfld) {
    if (n < 2 || n > 1025 || !nf || nf > 1024 || nx != 3*n || no != 3 ||
        nfld != 6*nf || !field || !bounded(xyz,nx,1e5) ||
        !bounded(observer,3,1e9) || !bounded(hz,nf,1e11)) return 1;
    double centre[3]{}, dir[3]{}, distance = 0;
    for (int j = 0; j < 3; ++j) {
        double lo = xyz[j], hi = xyz[j];
        for (size_t i = 1; i < n; ++i) {
            lo = std::min(lo, xyz[3*i+j]);
            hi = std::max(hi, xyz[3*i+j]);
        }
        centre[j] = 0.5*(hi+lo);
        dir[j] = (observer[j]-centre[j])*1e-3;
        distance += dir[j]*dir[j];
    }
    distance = std::sqrt(distance);
    if (distance < 1e-6) return 1;
    for (double& x : dir) x /= distance;
    using Complex = std::complex<double>;
    for (size_t f = 0; f < nf; ++f) {
        if (hz[f] <= 0) return 1;
        const double k = (2*pi/c)*hz[f];
        // Integrate exp(+jk n.r') dl exactly along each straight element.
        // For a closed loop the unweighted line integral is identically
        // zero. Subtract it before accumulation to preserve small fields.
        const bool loop = std::equal(xyz, xyz+3, xyz+3*(n-1));
        std::array<Complex,3> sum{};
        for (size_t i = 1; i < n; ++i) {
            double step[3], half = 0, phase = 0, length2 = 0;
            for (int j = 0; j < 3; ++j) {
                const double a = (xyz[3*(i-1)+j]-centre[j])*1e-3;
                const double b = (xyz[3*i+j]-centre[j])*1e-3;
                step[j] = b-a;
                length2 += step[j]*step[j];
                half += 0.5*k*dir[j]*step[j];
                phase += 0.5*k*dir[j]*(a+b);
            }
            if (length2 == 0) return 1;
            const double sinc = half == 0 ? 1 : std::sin(half)/half;
            const Complex w(std::cos(phase)*sinc - (loop ? 1.0 : 0.0), std::sin(phase)*sinc);
            for (int j = 0; j < 3; ++j) sum[j] += w*step[j];
        }
        Complex along{};
        for (int j = 0; j < 3; ++j) along += sum[j]*dir[j];
        const Complex gain = Complex(0, -eta*k/(4*pi*distance)) * std::polar(1., -k*distance);
        for (int j = 0; j < 3; ++j) {
            const Complex e = (sum[j]-along*dir[j])*gain;
            field[6*f+2*j] = e.real();
            field[6*f+2*j+1] = e.imag();
        }
    }
    return bounded(field,nfld,1e18) ? 0 : 2;
}
