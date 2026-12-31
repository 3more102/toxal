#include "toxal/physics/optical_fdtd_pml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
struct Coeff {double scale,drive;};
struct Grid {
    std::array<std::size_t,3> n;
    std::size_t plane,count;
    double eps;
    long double volume,ratio;
    std::array<std::vector<Coeff>,3> e,h;
};
void positive(double v){
    if(!(v>0)||!std::isfinite(v))
        throw std::invalid_argument("PML expects finite positive dielectric and step");
}
void finite_input(double v){
    if(!std::isfinite(v))throw std::invalid_argument("PML initial field is nonfinite");
}
double check(double v){
    if(!std::isfinite(v))throw std::overflow_error("PML produced nonfinite split or total field");
    return v;
}
template<class Field> double sum(const Field& f,std::size_t a,std::size_t p) {
    return check(f[a][0][p]+f[a][1][p]);
}
double energy(const Grid& g,const OpticalPml3DState& state) {
    long double total=0;
    for(std::size_t a=0;a<3;++a)for(std::size_t p=0;p<g.count;++p){
        const long double e=sum(state.electric,a,p),h=sum(state.scaled_magnetic_half,a,p);
        total+=g.eps*e*e+h*h;
    }
    const long double v=g.volume*total/2;
    if(!std::isfinite(v)||v>std::numeric_limits<double>::max())
        throw std::overflow_error("PML energy proxy out of range");
    return static_cast<double>(v);
}
Grid prepare(const OpticalFdtd3DGrid& in,double dt,const OpticalPml3DProfile& p,
             const OpticalPml3DState& state,double& maximum) {
    positive(dt);positive(in.relative_permittivity);
    const auto [nx,ny,nz]=in.shape;
    constexpr auto max=std::numeric_limits<std::size_t>::max();
    if(nx<2||ny<2||nz<2||nx>max/ny||nx*ny>max/nz)
        throw std::invalid_argument("PML grid extent invalid");
    if(p.grading_order<1||p.grading_order>8)
        throw std::invalid_argument("PML grading order must be 1..8");
    Grid g{in.shape,nx*ny,nx*ny*nz,in.relative_permittivity,1,0,{},{}};
    std::array<double,3> s{};
    for(std::size_t a=0;a<3;++a) {
        positive(in.spacing_m[a]);
        s[a]=static_cast<double>(static_cast<long double>(optical_speed_of_light)*dt/in.spacing_m[a]);
        positive(s[a]);g.volume*=in.spacing_m[a];
        const auto thick=p.thickness_cells[a];
        const double rate=p.peak_rate_per_s[a];
        const long double peak=static_cast<long double>(rate)*dt;
        if(thick>(in.shape[a]-1)/2||!std::isfinite(rate)||rate<0||
            (thick==0&&rate!=0)||!std::isfinite(peak)||peak>2)
            throw std::invalid_argument("PML thickness/rate invalid, require nonoverlap and rate*dt<=2");
        const auto coeff=[&](double pos,bool electric){
            double f=0;
            if(thick>0){
                const double t=static_cast<double>(thick),size=static_cast<double>(in.shape[a]);
                f=std::max({0.,(t-pos)/t,(pos-(size-t))/t});
            }
            const long double k=peak*std::pow(f,static_cast<int>(p.grading_order))/2;
            const long double denom=1+k;
            return Coeff{static_cast<double>((1-k)/denom),
                static_cast<double>(static_cast<long double>(s[a])/denom/(electric?g.eps:1.))};
        };
        g.e[a].resize(in.shape[a]);g.h[a].resize(in.shape[a]);
        for(std::size_t j=0;j<in.shape[a];++j){
            g.e[a][j]=coeff(static_cast<double>(j),true);
            g.h[a][j]=coeff(static_cast<double>(j)+.5,false);
            if(!std::isfinite(g.e[a][j].drive)||!std::isfinite(g.h[a][j].drive))
                throw std::overflow_error("PML update coefficient out of range");
        }
    }
    if(!(g.volume>0)||!std::isfinite(g.volume))
        throw std::invalid_argument("PML cell volume out of range");
    g.ratio=std::hypot(static_cast<long double>(s[0]),static_cast<long double>(s[1]),
            static_cast<long double>(s[2]))/std::sqrt(static_cast<long double>(g.eps));
    constexpr long double limit=1-8*std::numeric_limits<double>::epsilon();
    if(!(g.ratio<limit))throw std::invalid_argument("PML 3D CFL violated");
    maximum=0;
    for(std::size_t a=0;a<3;++a)for(std::size_t b=0;b<2;++b)
        for(auto f:{&state.electric[a][b],&state.scaled_magnetic_half[a][b]}){
            if(f->size()!=g.count)throw std::invalid_argument("PML split extent mismatch");
            for(double x:*f){finite_input(x);maximum=std::max(maximum,std::abs(x));}
        }
    return g;
}
template<class F>void visit(const Grid& g,F func){
    const auto [nx,ny,nz]=g.n;
    for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto p=i+nx*j+g.plane*k;
        const std::array<std::size_t,3> plus{i+1<nx?p+1:p-(nx-1),j+1<ny?p+nx:p-(ny-1)*nx,k+1<nz?p+g.plane:p-(nz-1)*g.plane};
        const std::array<std::size_t,3> minus{i?p-1:p+nx-1,j?p-nx:p+(ny-1)*nx,k?p-g.plane:p+(nz-1)*g.plane};
        func(p,std::array<std::size_t,3>{i,j,k},plus,minus);
    }
}
}
OpticalPml3DState split_optical_pml_3d(const OpticalFdtd3DState& initial) {
    OpticalPml3DState r;
    const auto n=initial.electric[0].size();
    for(std::size_t a=0;a<3;++a){
        if(initial.electric[a].size()!=n||initial.scaled_magnetic_half[a].size()!=n)
            throw std::invalid_argument("PML initialization component extent mismatch");
        for(std::size_t b=0;b<2;++b){r.electric[a][b].resize(n);r.scaled_magnetic_half[a][b].resize(n);}
        for(std::size_t i=0;i<n;++i){
            const double e=initial.electric[a][i],h=initial.scaled_magnetic_half[a][i];
            finite_input(e);finite_input(h);
            r.electric[a][0][i]=e/2;r.electric[a][1][i]=e-r.electric[a][0][i];
            r.scaled_magnetic_half[a][0][i]=h/2;r.scaled_magnetic_half[a][1][i]=h-r.scaled_magnetic_half[a][0][i];
        }
    }
    return r;
}
OpticalFdtd3DState combine_optical_pml_3d(const OpticalPml3DState& state) {
    OpticalFdtd3DState r;
    const auto n=state.electric[0][0].size();
    for(std::size_t a=0;a<3;++a){
        for(std::size_t b=0;b<2;++b)
            if(state.electric[a][b].size()!=n||state.scaled_magnetic_half[a][b].size()!=n)
                throw std::invalid_argument("PML combine component extent mismatch");
        r.electric[a].resize(n);r.scaled_magnetic_half[a].resize(n);
        for(std::size_t i=0;i<n;++i){
            r.electric[a][i]=sum(state.electric,a,i);
            r.scaled_magnetic_half[a][i]=sum(state.scaled_magnetic_half,a,i);
        }
    }
    return r;
}
OpticalPml3DResult solve_optical_fdtd_pml_3d(const OpticalFdtd3DGrid& grid,double dt,
    const OpticalPml3DProfile& profile,const OpticalPml3DState& initial,std::size_t steps){
    double peak=0;
    const auto g=prepare(grid,dt,profile,initial,peak);
    auto state=initial;
    const double before=energy(g,state),first_peak=peak;
    auto& E=state.electric;auto& H=state.scaled_magnetic_half;
    for(std::size_t step=0;step<steps;++step){
        visit(g,[&](auto p,const auto& ijk,const auto& plus,const auto&){
            for(std::size_t a=0;a<3;++a){
                const auto b=(a+1)%3,c=(a+2)%3;
                const auto cb=g.h[b][ijk[b]],cc=g.h[c][ijk[c]];
                H[a][0][p]=check(cb.scale*H[a][0][p]-cb.drive*(sum(E,c,plus[b])-sum(E,c,p)));
                H[a][1][p]=check(cc.scale*H[a][1][p]+cc.drive*(sum(E,b,plus[c])-sum(E,b,p)));
                peak=std::max({peak,std::abs(H[a][0][p]),std::abs(H[a][1][p])});
            }
        });
        visit(g,[&](auto p,const auto& ijk,const auto&,const auto& minus){
            for(std::size_t a=0;a<3;++a){
                const auto b=(a+1)%3,c=(a+2)%3;
                const auto cb=g.e[b][ijk[b]],cc=g.e[c][ijk[c]];
                E[a][0][p]=check(cb.scale*E[a][0][p]+cb.drive*(sum(H,c,p)-sum(H,c,minus[b])));
                E[a][1][p]=check(cc.scale*E[a][1][p]-cc.drive*(sum(H,b,p)-sum(H,b,minus[c])));
                peak=std::max({peak,std::abs(E[a][0][p]),std::abs(E[a][1][p])});
            }
        });
    }
    const double after=energy(g,state);
    return {std::move(state),static_cast<double>(g.ratio),before,after,first_peak,peak};
}
}
