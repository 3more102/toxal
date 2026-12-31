#include "toxal/physics/optical_fdtd_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
struct Grid {
    std::size_t nx,ny,nz,plane,count;
    std::array<double,3> s;
    double eps;
    long double volume, ratio;
};
void positive(double x) {
    if(!(x>0)||!std::isfinite(x))
        throw std::invalid_argument("3D FDTD expects finite positive material and step data");
}
void check_field(double x) {
    if(!std::isfinite(x))
        throw std::overflow_error("nonfinite 3D FDTD output field");
}
double diagnostic(long double x) {
    if(!std::isfinite(x)||x<0||x>std::numeric_limits<double>::max())
        throw std::overflow_error("3D FDTD diagnostic out of range");
    return static_cast<double>(x);
}
Grid prepare(const OpticalFdtd3DGrid& in,double dt,const OpticalFdtd3DState& state) {
    positive(dt);positive(in.relative_permittivity);
    const auto [nx,ny,nz]=in.shape;
    constexpr auto max=std::numeric_limits<std::size_t>::max();
    if(nx<2||ny<2||nz<2||nx>max/ny||nx*ny>max/nz)
        throw std::invalid_argument("3D FDTD grid dimensions invalid or overflowing");
    Grid g{nx,ny,nz,nx*ny,nx*ny*nz,{},in.relative_permittivity,1,0};
    for(std::size_t a=0;a<3;++a) {
        positive(in.spacing_m[a]);
        g.s[a]=static_cast<double>(static_cast<long double>(optical_speed_of_light)*dt/in.spacing_m[a]);
        positive(g.s[a]);
        g.volume*=in.spacing_m[a];
    }
    if(!(g.volume>0)||!std::isfinite(g.volume))
        throw std::invalid_argument("3D FDTD cell volume out of range");
    const long double norm=std::hypot(static_cast<long double>(g.s[0]),
        static_cast<long double>(g.s[1]),static_cast<long double>(g.s[2]));
    g.ratio=norm/std::sqrt(static_cast<long double>(g.eps));
    constexpr long double limit=1-8*std::numeric_limits<double>::epsilon();
    if(!(g.ratio<limit))
        throw std::invalid_argument("3D FDTD strict multidimensional CFL violated");
    for(std::size_t a=0;a<3;++a) {
        for(const auto* v:{&state.electric[a],&state.scaled_magnetic_half[a]}) {
            if(v->size()!=g.count)
                throw std::invalid_argument("3D FDTD component extent mismatch");
            if(!std::all_of(v->begin(),v->end(),[](double x){return std::isfinite(x);}))
                throw std::invalid_argument("3D FDTD initial field is nonfinite");
        }
    }
    return g;
}
template<typename F> void visit(const Grid& g,F func) {
    for(std::size_t k=0;k<g.nz;++k)
        for(std::size_t j=0;j<g.ny;++j)
            for(std::size_t i=0;i<g.nx;++i) {
                const auto p=i+j*g.nx+k*g.plane;
                const std::array<std::size_t,3> plus{
                    i+1<g.nx?p+1:p-(g.nx-1),
                    j+1<g.ny?p+g.nx:p-(g.ny-1)*g.nx,
                    k+1<g.nz?p+g.plane:p-(g.nz-1)*g.plane};
                const std::array<std::size_t,3> minus{
                    i?p-1:p+g.nx-1,
                    j?p-g.nx:p+(g.ny-1)*g.nx,
                    k?p-g.plane:p+(g.nz-1)*g.plane};
                func(p,plus,minus);
            }
}
OpticalFdtd3DDiagnostics diagnostics(const Grid& g,const OpticalFdtd3DState& state) {
    const auto& E=state.electric;const auto& H=state.scaled_magnetic_half;
    const std::array<long double,3> s{g.s[0],g.s[1],g.s[2]};
    const long double rest=static_cast<long double>(g.eps)-s[0]*s[0]-s[1]*s[1]-s[2]*s[2];
    if(!(rest>0))throw std::overflow_error("3D FDTD energy CFL margin lost");
    long double total=0,div_e=0,div_h=0;
    visit(g,[&](auto p,const auto& plus,const auto& minus) {
        long double de=0,dh=0;
        for(std::size_t a=0;a<3;++a) {
            de+=s[a]*(static_cast<long double>(E[a][p])-E[a][minus[a]]);
            dh+=s[a]*(static_cast<long double>(H[a][plus[a]])-H[a][p]);
        }
        div_e=std::max(div_e,std::abs(de)*g.eps);
        div_h=std::max(div_h,std::abs(dh));
        // Positive energy decomposition using periodic discrete curl/div
        // identity and symmetric neighbor sum, avoiding subtracting a
        // nearly cancelling magnetic cross term near the CFL limit.
        total+=de*de/4;
        for(std::size_t a=0;a<3;++a) {
            const auto b=(a+1)%3,c=(a+2)%3;
            const long double curl=s[b]*(static_cast<long double>(E[c][plus[b]])-E[c][p])
                -s[c]*(static_cast<long double>(E[b][plus[c]])-E[b][p]);
            const long double mid=static_cast<long double>(H[a][p])-curl/2;
            const long double e=E[a][p];
            total+=mid*mid+rest*e*e;
            for(std::size_t axis=0;axis<3;++axis) {
                const long double pair=s[axis]*(e+E[a][plus[axis]])/2;
                total+=pair*pair;
            }
        }
    });
    return {diagnostic(g.volume*total/2),diagnostic(div_e),diagnostic(div_h)};
}
}
OpticalFdtd3DResult solve_optical_fdtd_3d_periodic(
    const OpticalFdtd3DGrid& input,double dt,const OpticalFdtd3DState& initial,std::size_t steps) {
    const Grid g=prepare(input,dt,initial);
    auto state=initial;
    const auto before=diagnostics(g,state);
    const auto& s=g.s;
    // Adjoints on the staggered periodic grid: forward curl for H, backward
    // curl for E. Updating a whole field before its partner is essential.
    for(std::size_t step=0;step<steps;++step) {
        visit(g,[&](auto p,const auto& plus,const auto&) {
            auto& E=state.electric;auto& H=state.scaled_magnetic_half;
            for(std::size_t a=0;a<3;++a) {
                const auto b=(a+1)%3,c=(a+2)%3;
                H[a][p]-=s[b]*(E[c][plus[b]]-E[c][p])-s[c]*(E[b][plus[c]]-E[b][p]);
                check_field(H[a][p]);
            }
        });
        visit(g,[&](auto p,const auto&,const auto& minus) {
            auto& E=state.electric;auto& H=state.scaled_magnetic_half;
            for(std::size_t a=0;a<3;++a) {
                const auto b=(a+1)%3,c=(a+2)%3;
                E[a][p]+=(s[b]*(H[c][p]-H[c][minus[b]])-s[c]*(H[b][p]-H[b][minus[c]]))/g.eps;
                check_field(E[a][p]);
            }
        });
    }
    const auto after=diagnostics(g,state);
    return {std::move(state),static_cast<double>(g.ratio),before,after};
}
}
