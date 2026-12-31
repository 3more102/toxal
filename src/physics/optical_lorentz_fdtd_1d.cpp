#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::optics {
namespace {
using W=long double;
bool positive(double v){return std::isfinite(v)&&v>0;}
bool nonnegative(double v){return std::isfinite(v)&&v>=0;}
double narrow(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("Lorentz FDTD numerical range exceeded");
    return static_cast<double>(x);
}
W energy(double dx,double s,std::span<const LorentzDielectric1D> m,
    std::span<const double> E,std::span<const double> H,std::span<const double> P,std::span<const double> V){
    W sum=0;
    for(size_t i=0;i<E.size();i++){
        size_t j=i+1==E.size()?0:i+1;
        W a=E[i],b=E[j],sw=s;
        W hm=static_cast<W>(H[i])-sw*(b-a)/2;
        W plus=sw*(a+b)/2;
        W residual=static_cast<W>(m[i].epsilon_infinity)-sw*sw;
        sum+=hm*hm+plus*plus+residual*a*a;
        if(m[i].strength>0) {
            W p=P[i],v=V[i];
            sum+=(p*p+v*v)/m[i].strength;
        }
    }
    return static_cast<W>(dx)*sum/2;
}
struct Local {
    W d{},g{},denom{},inv_eps{},strength{};
};
}
LorentzFdtd1DResult solve_lorentz_fdtd_1d_periodic(double dx,double dt,
    std::span<const LorentzDielectric1D> material,std::span<const double> e0,
    std::span<const double> h0,std::span<const double> p0,
    std::span<const double> v0,std::size_t steps){
    if(!positive(dx)||!positive(dt))throw std::invalid_argument("invalid Lorentz FDTD grid/time step");
    const size_t n=material.size();
    if(n<2||e0.size()!=n||h0.size()!=n||p0.size()!=n||v0.size()!=n)
        throw std::invalid_argument("Lorentz FDTD requires equal periodic spans of at least two nodes");
    double min_eps=std::numeric_limits<double>::infinity();
    bool all_zero=true;
    std::vector<Local> coeff(n);
    for(size_t i=0;i<n;i++){
        const auto m=material[i];
        if(!positive(m.epsilon_infinity)||!nonnegative(m.strength)||
           !nonnegative(m.resonance_rad_s)||!nonnegative(m.damping_rad_s)||
           (m.strength>0&&!positive(m.resonance_rad_s)))
            throw std::invalid_argument("invalid passive Lorentz dielectric");
        if(!std::isfinite(e0[i])||!std::isfinite(h0[i])||!std::isfinite(p0[i])||!std::isfinite(v0[i]))
            throw std::invalid_argument("nonfinite initial Lorentz state");
        if(m.strength==0&&(p0[i]!=0||v0[i]!=0))
            throw std::invalid_argument("nondispersive node requires zero oscillator state");
        all_zero=all_zero&&m.strength==0;
        min_eps=std::min(min_eps,m.epsilon_infinity);
        auto& c=coeff[i];c.inv_eps=1/static_cast<W>(m.epsilon_infinity);c.strength=m.strength;
        if(m.strength>0){
            c.d=static_cast<W>(dt)*m.resonance_rad_s/2;
            c.g=static_cast<W>(dt)*m.damping_rad_s/2;
            c.denom=1+c.g+c.d*c.d*(1+c.strength*c.inv_eps);
            if(!std::isfinite(c.denom)||!std::isfinite(c.inv_eps)||!(c.d>0))
                throw std::overflow_error("unsupported Lorentz local coefficient range");
        }
    }
    const double s=narrow(static_cast<W>(optical_speed_of_light)*dt/dx);
    const W ratio=static_cast<W>(s)/std::sqrt(static_cast<W>(min_eps));
    if(!(s>0)||!(ratio<1-8*std::numeric_limits<double>::epsilon()))
        throw std::invalid_argument("Lorentz FDTD Courant ratio must be strictly below one");
    if(all_zero){
        std::vector<double> eps;eps.reserve(n);
        for(auto m:material)eps.push_back(m.epsilon_infinity);
        auto r=solve_optical_fdtd_1d_periodic(dx,dt,eps,e0,h0,steps);
        return {std::move(r.electric),std::move(r.scaled_magnetic_half),
            std::vector<double>(p0.begin(),p0.end()),std::vector<double>(v0.begin(),v0.end()),
            r.courant_ratio,r.initial_modified_energy,r.final_modified_energy,0};
    }
    std::vector<double> e(e0.begin(),e0.end()),h(h0.begin(),h0.end()),
                        p(p0.begin(),p0.end()),v(v0.begin(),v0.end());
    const double initial=narrow(energy(dx,s,material,e,h,p,v));
    W removed=0;
    for(size_t step=0;step<steps;step++){
        for(size_t i=0;i<n;i++){
            size_t j=i+1==n?0:i+1;
            h[i]=narrow(static_cast<W>(h[i])-static_cast<W>(s)*(static_cast<W>(e[j])-e[i]));
        }
        for(size_t i=0;i<n;i++){
            size_t j=i?i-1:n-1;
            const W F=-static_cast<W>(s)*(static_cast<W>(h[i])-h[j]);
            const auto& c=coeff[i];
            if(c.strength==0){
                e[i]=narrow(static_cast<W>(e[i])+F*c.inv_eps);
                continue;
            }
            // Exact 3-variable local midpoint elimination. Ampere's law:
            // eps_inf*(E'-E)+(P'-P)=F, P'-P=2*d*v_mid.
            const W em_free=static_cast<W>(e[i])+F*c.inv_eps/2;
            const W vm=(static_cast<W>(v[i])+c.d*(c.strength*em_free-p[i]))/c.denom;
            const W dp=2*c.d*vm;
            e[i]=narrow(static_cast<W>(e[i])+(F-dp)*c.inv_eps);
            p[i]=narrow(static_cast<W>(p[i])+dp);
            v[i]=narrow(2*vm-v[i]);
            if(c.g>0)removed+=static_cast<W>(dx)*2*c.g*vm*vm/c.strength;
        }
    }
    const double final=narrow(energy(dx,s,material,e,h,p,v));
    return {std::move(e),std::move(h),std::move(p),std::move(v),
            static_cast<double>(ratio),initial,final,narrow(removed)};
}
}
