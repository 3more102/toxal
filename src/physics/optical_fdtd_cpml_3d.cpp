#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
struct Coeff {
    double b,a,inverse_kappa;
    bool memory;
};
struct Grid {
    std::array<std::size_t,3> n;
    std::size_t plane,count;
    double eps;
    std::array<double,3> s;
    long double volume,ratio;
    std::array<std::vector<Coeff>,3> ec,hc;
};
void positive(double x) {
    if(!(x>0.)||!std::isfinite(x))throw std::invalid_argument("CPML expects positive finite grid, dielectric and step.");
}
double checked(double x) {
    if(!std::isfinite(x))throw std::overflow_error("CPML nonfinite field or memory.");
    return x;
}
template<class F>void visit(const Grid& g,F f) {
    const auto [nx,ny,nz]=g.n;
    for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i) {
        const auto p=i+nx*j+g.plane*k;
        const std::array<std::size_t,3> plus{i+1<nx?p+1:p-(nx-1),j+1<ny?p+nx:p-(ny-1)*nx,k+1<nz?p+g.plane:p-(nz-1)*g.plane};
        const std::array<std::size_t,3> minus{i?p-1:p+nx-1,j?p-nx:p+(ny-1)*nx,k?p-g.plane:p+(nz-1)*g.plane};
        f(p,std::array<std::size_t,3>{i,j,k},plus,minus);
    }
}
double energy(const Grid& g,const OpticalFdtd3DState& q) {
    long double u=0.;
    for(std::size_t a=0;a<3;++a)for(std::size_t p=0;p<g.count;++p) {
        const long double e=q.electric[a][p],h=q.scaled_magnetic_half[a][p];
        u+=static_cast<long double>(g.eps)*e*e+h*h;
    }
    const long double x=g.volume*u/2.;
    if(!std::isfinite(x)||x>std::numeric_limits<double>::max())throw std::overflow_error("CPML energy proxy overflow.");
    return static_cast<double>(x);
}
Grid prepare(const OpticalFdtd3DGrid& in,double dt,const OpticalCpml3DProfile& p,
             const OpticalCpml3DState& q,double& pf,double& pm) {
    positive(dt);positive(in.relative_permittivity);
    const auto [nx,ny,nz]=in.shape;
    constexpr auto max=std::numeric_limits<std::size_t>::max();
    if(nx<2||ny<2||nz<2||nx>max/ny||nx*ny>max/nz)
        throw std::invalid_argument("CPML invalid grid extent.");
    if(p.grading_order<1||p.grading_order>8)
        throw std::invalid_argument("CPML grading order must be 1..8.");
    Grid g{in.shape,nx*ny,nx*ny*nz,in.relative_permittivity,{},1.,0.,{},{}};
    for(std::size_t a=0;a<3;++a) {
        positive(in.spacing_m[a]);g.volume*=in.spacing_m[a];
        g.s[a]=static_cast<double>(static_cast<long double>(optical_speed_of_light)*dt/in.spacing_m[a]);
        positive(g.s[a]);
        const auto thick=p.thickness_cells[a];const double kappa=p.peak_kappa[a];
        const long double sd=static_cast<long double>(p.peak_rate_per_s[a])*dt;
        const long double ad=static_cast<long double>(p.alpha_rate_per_s[a])*dt;
        if(thick>(in.shape[a]-1)/2||!std::isfinite(sd)||sd<0||sd>2||
            !std::isfinite(ad)||ad<0||ad>2||!std::isfinite(kappa)||kappa<1||kappa>8||
            (thick==0&&(sd!=0||ad!=0||kappa!=1)))
            throw std::invalid_argument("CPML profile violates collar, damping or kappa limits.");
        const auto coeff=[&](long double position) {
            long double f=0.;
            if(thick) {
                const long double t=thick,size=in.shape[a];
                f=std::max({0.L,(t-position)/t,(position-(size-t))/t});
            }
            const long double grade=std::pow(f,static_cast<int>(p.grading_order));
            const long double sigma=sd*grade,k=1+(kappa-1)*grade;
            // Alpha is tapered to the outer edge, only within active collar.
            // At sigma=0, convolution source and memory must vanish.
            const long double alpha=f>0?ad*(1-f):0.;
            if(sigma==0)return Coeff{1.,0.,static_cast<double>(1/k),false};
            const long double rate=sigma/k+alpha;
            const long double em1=std::expm1(-rate);
            const long double aa=(sigma/k)/(sigma+k*alpha)*em1;
            const auto a64=static_cast<double>(aa);
            const auto b64=static_cast<double>(1+em1);
            if(!std::isfinite(a64)||!std::isfinite(b64)||a64>0||b64<0||b64>1)
                throw std::overflow_error("CPML invalid recursion coefficient.");
            // Even if a64 rounds to zero, a finite active history is preserved.
            return Coeff{b64,a64,static_cast<double>(1/k),true};
        };
        g.ec[a].resize(g.n[a]);g.hc[a].resize(g.n[a]);
        for(std::size_t i=0;i<g.n[a];++i) {
            g.ec[a][i]=coeff(static_cast<long double>(i));
            g.hc[a][i]=coeff(static_cast<long double>(i)+.5L);
        }
    }
    if(!(g.volume>0)||!std::isfinite(g.volume))
        throw std::invalid_argument("CPML cell volume out of range.");
    g.ratio=std::hypot(static_cast<long double>(g.s[0]),static_cast<long double>(g.s[1]),static_cast<long double>(g.s[2]))/std::sqrt(static_cast<long double>(g.eps));
    if(!(g.ratio<1-8*std::numeric_limits<double>::epsilon()))
        throw std::invalid_argument("CPML strict 3D CFL violated.");
    for(std::size_t a=0;a<3;++a) {
        for(auto x:{&q.field.electric[a],&q.field.scaled_magnetic_half[a]})
            if(x->size()!=g.count)throw std::invalid_argument("CPML field extent mismatch.");
        for(std::size_t b=0;b<2;++b)
            for(auto x:{&q.electric_memory[a][b],&q.magnetic_memory_half[a][b]})
                if(x->size()!=g.count)throw std::invalid_argument("CPML memory extent mismatch.");
    }
    pf=pm=0.;
    visit(g,[&](auto i,const auto& xyz,const auto&,const auto&) {
        for(std::size_t a=0;a<3;++a) {
            for(double v:{q.field.electric[a][i],q.field.scaled_magnetic_half[a][i]}) {
                if(!std::isfinite(v))throw std::invalid_argument("CPML initial field nonfinite.");
                pf=std::max(pf,std::abs(v));
            }
            for(std::size_t b=0;b<2;++b) {
                const auto d=(a+b+1)%3;
                const auto em=q.electric_memory[a][b][i],hm=q.magnetic_memory_half[a][b][i];
                if(!std::isfinite(em)||!std::isfinite(hm)||
                   (!g.ec[d][xyz[d]].memory&&em!=0.)||(!g.hc[d][xyz[d]].memory&&hm!=0.))
                    throw std::invalid_argument("CPML memory nonfinite or nonzero without damping support.");
                pm=std::max({pm,std::abs(em),std::abs(hm)});
            }
        }
    });
    return g;
}
double transform(double diff,const Coeff& c,double& memory,double& peak) {
    if(c.memory) {
        memory=checked(c.b*memory+c.a*diff);
        peak=std::max(peak,std::abs(memory));
    }
    return checked(c.inverse_kappa*diff+memory);
}
}
OpticalCpml3DState initialize_optical_cpml_3d(const OpticalFdtd3DState& initial) {
    const auto n=initial.electric[0].size();
    OpticalCpml3DState q;q.field=initial;
    for(std::size_t a=0;a<3;++a) {
        for(auto x:{&initial.electric[a],&initial.scaled_magnetic_half[a]}) {
            if(x->size()!=n)throw std::invalid_argument("CPML initial extent mismatch.");
            for(double v:*x)if(!std::isfinite(v))throw std::invalid_argument("CPML initial field nonfinite.");
        }
        for(std::size_t b=0;b<2;++b) {
            q.electric_memory[a][b].resize(n);
            q.magnetic_memory_half[a][b].resize(n);
        }
    }
    return q;
}
OpticalCpml3DResult solve_optical_fdtd_cpml_3d(
    const OpticalFdtd3DGrid& grid,double dt,const OpticalCpml3DProfile& profile,
    const OpticalCpml3DState& initial,std::size_t steps) {
    double pf=0,pm=0;
    const auto g=prepare(grid,dt,profile,initial,pf,pm);
    auto q=initial;auto& E=q.field.electric;auto& H=q.field.scaled_magnetic_half;
    const double before=energy(g,q.field);
    for(std::size_t step=0;step<steps;++step) {
        visit(g,[&](auto p,const auto& xyz,const auto& plus,const auto&) {
            for(std::size_t a=0;a<3;++a) {
                const auto b=(a+1)%3,c=(a+2)%3;
                const double db=transform(E[c][plus[b]]-E[c][p],g.hc[b][xyz[b]],q.magnetic_memory_half[a][0][p],pm);
                const double dc=transform(E[b][plus[c]]-E[b][p],g.hc[c][xyz[c]],q.magnetic_memory_half[a][1][p],pm);
                H[a][p]=checked(H[a][p]-(g.s[b]*db-g.s[c]*dc));
                pf=std::max(pf,std::abs(H[a][p]));
            }
        });
        visit(g,[&](auto p,const auto& xyz,const auto&,const auto& minus) {
            for(std::size_t a=0;a<3;++a) {
                const auto b=(a+1)%3,c=(a+2)%3;
                const double db=transform(H[c][p]-H[c][minus[b]],g.ec[b][xyz[b]],q.electric_memory[a][0][p],pm);
                const double dc=transform(H[b][p]-H[b][minus[c]],g.ec[c][xyz[c]],q.electric_memory[a][1][p],pm);
                E[a][p]=checked(E[a][p]+(g.s[b]*db-g.s[c]*dc)/g.eps);
                pf=std::max(pf,std::abs(E[a][p]));
            }
        });
    }
    const double after=energy(g,q.field);
    return {std::move(q),static_cast<double>(g.ratio),before,after,pf,pm};
}
} // namespace toxal::optics
