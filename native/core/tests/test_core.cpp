// SPDX-License-Identifier: GPL-3.0-only
#include "pcbphys.hpp"
#include "core/fft.hpp"
#include <cmath>
#include <cstdio>
#include <limits>

#define CHECK(x) do { if (!(x)) { \
    std::fprintf(stderr,"Core C++ check failed at %d: %s\n",__LINE__,#x); return 1; \
} } while (0)

int main() {
    using namespace pcbphys;
    // Direct DFT for even and odd half-period grids, including Nyquist.
    for (unsigned n : {1,2,3,4,5,6,8,9,10,15,25,30,32,45,75,81,125,144,180,256,375}) {
        for (auto stop : {n/2 + 1, n/4 + 1, n/12 + 1, n/30 + 1, 1u}) {
            std::vector<si::Complex> z;
            for (unsigned i=0; i<stop; ++i)
                z.emplace_back(std::cos(.4*i), std::sin(.7*i));
            const auto v = core::irfft(z,n);
            CHECK(v.size()==n);
            for (unsigned j=0; j<n; ++j) {
                double expected=z.front().real();
                for (unsigned i=1; i<stop; ++i) {
                    double angle=6.2831853071795864769*i*j/n;
                    expected+=(2*i==n ? 1 : 2)*(z[i]*std::polar(1.0,angle)).real();
                }
                CHECK(std::abs(v[j]-expected/n)<5e-14);
            }
        }
    }
    try { core::irfft({1},7); return 2; } catch(const std::invalid_argument&) {}

    const si::Line piece{10,.4,.035,{250e-9},{100e-12},{80e-12}};
    si::Medium medium{};
    medium.reference_ohm=50; medium.modes=1;
    core::SignalSession session;
    si::Channel chain(8,piece);
    const std::vector<double> f{0,3e8,1e9};
    core::update(session,medium,chain,f);
    chain[3].length_mm=15;
    const auto& now=core::update(session,medium,chain,f);
    CHECK(session.stats.reused==7 && session.stats.calculated==9 && session.stats.joined==10);
    CHECK(std::abs(now[2][0].through-si::network(medium,chain,f)[2][0].through)<1e-14);
    chain[4].c_f_m[0]=-1;
    try { core::update(session,medium,chain,f); return 3; } catch (const std::exception&) {}
    chain[4]=piece;
    CHECK(std::abs(core::update(session,medium,chain,f)[2][0].through-
                   si::network(medium,chain,f)[2][0].through)<1e-14);
    CHECK(session.stats.rebuilds==2);

    const std::array<double,4> l{250e-9,20e-9,20e-9,320e-9};
    const std::array<double,4> c{100e-12,-13e-12,-13e-12,85e-12};
    core::Pairs parts{core::modes(l,c,40,40,50,4.2,true)};
    core::Pairs diagonal{core::modes(l,c,40,40,50,4.2,true,true)};
    core::CouplingSession bus;
    const auto& four=core::update(bus,parts,f);
    const auto a=core::decompose(parts,diagonal,f,four,{1,3,3});
    CHECK(a.residual<1e-12 && a.boundary<1e-12);
    CHECK(std::abs(four[2][12])>1e-6);
    CHECK(std::abs(four[2][12]-four[2][3])<1e-12);
    const double t[]{0,1,3,4}, v[]{0,1,-1,0};
    const auto w=core::sample(t,v,v,v,4,0,.5,3.5);
    CHECK(std::abs(w.uniform_mean_v)<1e-15 && w.worst_at_ps==1);
    CHECK(w.min_v==-1 && w.max_v==1);

    const std::int64_t index[]{0,1,2};
    const double grad[]{-1,-1,1,0,0,1}, area=.5, sheet=2, rho=.001, one=1;
    const std::int32_t layer=0;
    const pcbphys_dc_mesh m{3,1,1,index,index,grad,&area,&sheet,&rho};
    const pcbphys_dc_pair drive{{1,index+1,&one},{1,index,&one},-1,0};
    const pcbphys_dc_input job{3,1,1,0,0,0,&m,&layer,&drive,nullptr,nullptr,nullptr};
    const auto dc=solve_dc(job);
    CHECK(dc.passed && dc.z.size()==1 && std::abs(dc.z.front()-1)<1e-12);

    double alpha[18]{}, beta[18]{};
    for (unsigned i=0;i<9;++i) if (i%3) beta[2*i]=.1;
    const pcbphys_loads_network net{3,18,50,f.data(),alpha,beta};
    const auto rc=loads::scan_rc(net,50,0,10);
    CHECK(std::abs(rc.summary.worst.peak-.1)<1e-14);
    CHECK(std::abs(loads::scan_disk(net,.5).worst.peak-.15)<1e-14);
    ThermalModel thermal({0}, {1}, {2.0}, {0.0, 1.0});
    const auto temperature = thermal.rise({2, 0, 0, 3});
    CHECK(temperature.size()==4 && std::abs(temperature[0]-3)<1e-12);
    CHECK(std::abs(temperature[2]-3)<1e-12 && std::abs(temperature[1]-2)<1e-12);
    try { thermal.rise({1}); return 4; } catch (const std::invalid_argument&) {}
    try { PolygonPlane plane({}); return 5; } catch (const KernelError&) {}
    return 0;
}
