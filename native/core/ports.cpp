// SPDX-License-Identifier: GPL-3.0-only
#include "checked.hpp"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>

namespace {
using namespace pcbphys;
using namespace pcbphys::core::abi;
using C = si::Complex;

inline C read(const double* data, std::size_t k) {
    const double re = data[2*k], im = data[2*k+1];
    check(std::isfinite(re) && std::isfinite(im));
    return {re,im};
}

template<int N>
pcbphys_signal_checks inspect(const double* data, std::size_t count) {
    using Matrix = Eigen::Matrix<C, N, N>;
    pcbphys_signal_checks out{};
    for (std::size_t k = 0; k < count; ++k, data += 2*N*N) {
        Matrix s;
        for (int i=0; i<N; ++i)
            for (int j=0; j<N; ++j)
                s(i,j) = read(data, i*N+j);
        const Matrix power = s.adjoint() * s;
        if (!power.allFinite()) throw std::domain_error("Nonfinite wave power");
        // Solve for the actual largest eigenvalue of S* S. Do not assume
        // losslessness, reciprocity or modal symmetry in the quality check.
        double squared;
        if constexpr (N == 2) {
            const double a = power(0,0).real(), d = power(1,1).real();
            squared = .5*a + .5*d + std::hypot(.5*(a-d),std::abs(power(1,0)));
        } else {
            Eigen::SelfAdjointEigenSolver<Matrix> solver(power, Eigen::EigenvaluesOnly);
            if (solver.info() != Eigen::Success) throw std::domain_error("Wave eigenvalues");
            squared = solver.eigenvalues()[N-1];
        }
        if (!std::isfinite(squared) || squared < 0) throw std::domain_error("Invalid wave energy");
        out.max_singular_value = std::max(out.max_singular_value, std::sqrt(squared));
        out.unitarity_max_abs = std::max(out.unitarity_max_abs,
                                         (power - Matrix::Identity()).cwiseAbs().maxCoeff());
        out.reciprocity_max_abs = std::max(out.reciprocity_max_abs,
                                          (s - s.transpose()).cwiseAbs().maxCoeff());
    }
    return out;
}
} // namespace

extern "C" int pcbphys_signal_inspect(unsigned ports, size_t n, const double* data,
                                       size_t size, pcbphys_signal_checks* out) {
    return invoke([&] {
        check((ports==2 || ports==4) && n && n<=65536 && data && size==2*n*ports*ports && out);
        *out = ports == 2 ? inspect<2>(data, n) : inspect<4>(data, n);
    });
}

extern "C" int pcbphys_signal_ports(unsigned modes, size_t n, const double* modal,
                                     size_t inputs, double* output, size_t size) {
    return invoke([&] {
        check((modes==1 || modes==2) && n && n<=65536 && modal && output &&
              inputs==6*n*modes && size==8*n*modes*modes);
        for (size_t k=0; k<n; ++k) {
            C block[3][2]{};
            for (unsigned b=0; b<3; ++b) {
                const auto i=(b*n+k)*modes;
                const C a=read(modal,i);
                if (modes==1) block[b][0]=a;
                else {
                    const C other=read(modal,i+1);
                    block[b][0]=.5*a+.5*other;
                    block[b][1]=.5*a-.5*other;
                }
            }
            for (unsigned i=0; i<2*modes; ++i)
                for (unsigned j=0; j<2*modes; ++j)
                    push(output,block[(i>=modes)+(j>=modes)][(i^j)&(modes-1)]);
        }
    });
}
