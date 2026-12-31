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
struct WorkLedger {
    std::size_t stride{};
    W incoming{},outgoing{},exchange{},exchange_magnitude{},damping{};
    W initial_total{},initial_pol{};
    std::vector<LorentzFdtdEnergySample1D> samples;
    void record(size_t step,double dx,double s,std::span<const LorentzDielectric1D> m,
                std::span<const double> e,std::span<const double> h,
                std::span<const double> p,std::span<const double> v){
        W ee=0,hh=0,corr=0,pp=0,vv=0,field=0;
        for(size_t i=0;i<e.size();i++){
            const size_t j=i+1==e.size()?0:i+1;
            const W E=e[i],H=h[i];
            ee+=static_cast<W>(m[i].epsilon_infinity)*E*E;
            hh+=H*H;
            corr-=static_cast<W>(s)*H*(static_cast<W>(e[j])-E);
            const W hm=H-static_cast<W>(s)*(static_cast<W>(e[j])-E)/2;
            const W plus=static_cast<W>(s)*(E+e[j])/2;
            const W residual=static_cast<W>(m[i].epsilon_infinity)-static_cast<W>(s)*s;
            field+=hm*hm+plus*plus+residual*E*E;
            if(m[i].strength>0){pp+=static_cast<W>(p[i])*p[i]/m[i].strength;vv+=static_cast<W>(v[i])*v[i]/m[i].strength;}
        }
        ee*=static_cast<W>(dx)/2;hh*=static_cast<W>(dx)/2;corr*=static_cast<W>(dx)/2;
        pp*=static_cast<W>(dx)/2;vv*=static_cast<W>(dx)/2;
        const W total=energy(dx,s,m,e,h,p,v),pol=pp+vv;
        if(step==0){initial_total=total;initial_pol=pol;}
        const W defect=total-initial_total-incoming+outgoing+damping;
        const W pol_defect=pol-initial_pol-exchange+damping;
        const W scale=std::max({total,initial_total,incoming,outgoing,damping});
        const W pscale=std::max({pol,initial_pol,exchange_magnitude,damping});
        samples.push_back({step,narrow(ee),narrow(hh),narrow(corr),narrow(pp),narrow(vv),
                           narrow(field*static_cast<W>(dx)/2),narrow(total),narrow(incoming),narrow(outgoing),
                           narrow(damping),narrow(exchange),narrow(defect),narrow(pol_defect),
                           narrow(scale==0?0:std::abs(defect)/scale),
                           narrow(pscale==0?0:std::abs(pol_defect)/pscale)});
    }
};
struct Local {
    W d{},g{},denom{},inv_eps{},strength{};
};

LorentzFdtd1DResult solve_impl(double dx,double dt,
    std::span<const LorentzDielectric1D> material,std::span<const double> e0,
    std::span<const double> h0,std::span<const double> p0,
    std::span<const double> v0,std::size_t steps,
    std::span<const double> source,WorkLedger* ledger){
    if(!positive(dx)||!positive(dt))throw std::invalid_argument("invalid Lorentz FDTD grid/time step");
    const size_t n=material.size();
    if(n<2||e0.size()!=n||h0.size()!=n||p0.size()!=n||v0.size()!=n)
        throw std::invalid_argument("Lorentz FDTD requires equal periodic spans of at least two nodes");
    if(ledger){
        if(!ledger->stride||steps/ledger->stride>=999999)
            throw std::invalid_argument("invalid or excessive Lorentz ledger stride");
        if(!source.empty()){
            if(steps>std::numeric_limits<size_t>::max()/n||source.size()!=steps*n)
                throw std::invalid_argument("invalid Lorentz source schedule size");
            for(double f:source)if(!std::isfinite(f))
                throw std::invalid_argument("nonfinite Lorentz source increment");
        }
        ledger->samples.reserve(steps/ledger->stride+2);
    }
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
    if(all_zero&&!ledger){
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
    if(ledger)ledger->record(0,dx,s,material,e,h,p,v);
    for(size_t step=0;step<steps;step++){
        for(size_t i=0;i<n;i++){
            size_t j=i+1==n?0:i+1;
            h[i]=narrow(static_cast<W>(h[i])-static_cast<W>(s)*(static_cast<W>(e[j])-e[i]));
        }
        for(size_t i=0;i<n;i++){
            size_t j=i?i-1:n-1;
            W F=-static_cast<W>(s)*(static_cast<W>(h[i])-h[j]);
            const W forcing=source.empty()?0:source[step*n+i];
            if(!source.empty())F+=forcing;
            const W old_e=e[i],old_p=p[i];
            const auto& c=coeff[i];
            if(c.strength==0){
                e[i]=narrow(static_cast<W>(e[i])+F*c.inv_eps);
                if(ledger){
                    const W work=static_cast<W>(dx)*(old_e+e[i])/2*forcing;
                    if(work>=0)ledger->incoming+=work;else ledger->outgoing-=work;
                }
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
            if(ledger){
                const W em=(old_e+e[i])/2;
                const W work=static_cast<W>(dx)*em*forcing;
                const W exchange=static_cast<W>(dx)*em*(static_cast<W>(p[i])-old_p);
                if(work>=0)ledger->incoming+=work;else ledger->outgoing-=work;
                ledger->exchange+=exchange;ledger->exchange_magnitude+=std::abs(exchange);
            }
        }
        if(ledger){
            ledger->damping=removed;
            if((step+1)%ledger->stride==0||step+1==steps)
                ledger->record(step+1,dx,s,material,e,h,p,v);
        }
    }
    const double final=narrow(energy(dx,s,material,e,h,p,v));
    return {std::move(e),std::move(h),std::move(p),std::move(v),
            static_cast<double>(ratio),initial,final,narrow(removed)};
}
}
// Preserve original source-free entry point and exact nondispersive delegation.
LorentzFdtd1DResult solve_lorentz_fdtd_1d_periodic(double dx,double dt,
    std::span<const LorentzDielectric1D> material,std::span<const double> e,
    std::span<const double> h,std::span<const double> p,std::span<const double> v,size_t steps){
    return solve_impl(dx,dt,material,e,h,p,v,steps,{},nullptr);
}
DrivenLorentzFdtd1DResult solve_driven_lorentz_fdtd_1d_periodic(double dx,double dt,
    std::span<const LorentzDielectric1D> material,std::span<const double> e,
    std::span<const double> h,std::span<const double> p,std::span<const double> v,size_t steps,
    std::span<const double> source,size_t stride){
    WorkLedger ledger{};ledger.stride=stride;
    auto state=solve_impl(dx,dt,material,e,h,p,v,steps,source,&ledger);
    DrivenLorentzFdtd1DResult out{std::move(state),std::move(ledger.samples)};
    for(const auto& x:out.ledger){
        out.maximum_sampled_relative_total_defect=std::max(out.maximum_sampled_relative_total_defect,x.total_relative_defect);
        out.maximum_sampled_relative_polarization_defect=std::max(out.maximum_sampled_relative_polarization_defect,x.polarization_relative_defect);
    }
    return out;
}
}
