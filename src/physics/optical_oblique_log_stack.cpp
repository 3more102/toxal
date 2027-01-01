#include "toxal/physics/optical_oblique_log_stack.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
constexpr W I{0,1};
constexpr long double pi=std::numbers::pi_v<long double>;
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
W longitudinal(W n,long double s){
    const W q2=(n-s)*(n+s);
    if(!finite(q2))throw std::overflow_error("oblique logarithmic longitudinal wavevector range");
    return std::sqrt(W{q2.real(),std::abs(q2.imag())});
}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};
    for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("oblique log stack output range");
    return static_cast<double>(x);
}
}
ObliqueLogStackResult oblique_incidence_log_stack(double lambda,double ni,double ne,double s,
    Polarization p,std::span<const Layer> layers){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||
        !(ne>0)||!std::isfinite(ne)||!(s>=0&&s<ni)||
        (p!=Polarization::te&&p!=Polarization::tm))
        throw std::invalid_argument("oblique log stack requires positive finite exterior indices/wavelength and propagating incident wave");
    for(const auto& l:layers)
        if(!finite(W{l.index.real(),l.index.imag()})||l.index.real()<0||l.index.imag()<0||
            l.index==Complex{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("oblique log stack requires passive nonzero layer and nonnegative finite thickness");
    const bool te=p==Polarization::te;
    const long double sw=s,niw=ni,new_=ne,k=2*pi/static_cast<long double>(lambda);
    const auto qi=longitudinal(W{niw},sw);
    const long double yi=te?qi.real():niw*niw/qi.real();
    if(!(yi>0)||!std::isfinite(yi))throw std::overflow_error("oblique incident admittance range");
    const W qe=longitudinal(W{new_},sw);
    const auto kind=ne>s?ExitWaveKind::Propagating:ne==s?ExitWaveKind::Critical:ExitWaveKind::Evanescent;
    // Critical TM has zero tangential electric field but finite H seed.
    // Keeping the pair (q,epsilon) avoids multiplying zero by infinity.
    const W e_seed=te?W{1}:qe,h_seed=te?qe:W{new_*new_};
    W e=e_seed,h=h_seed;
    long double log_norm=0,phase=0;
    auto normalize=[&]{
        const auto scale=std::max(std::abs(e),std::abs(h));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("oblique log state range");
        e/=scale;h/=scale;log_norm+=std::log(scale);
    };
    normalize();
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()},eps=n*n,q=longitudinal(n,sw);
        const long double u=k*l.thickness_m;
        const W delta=q*u,z=2.L*I*delta;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("oblique logarithmic longitudinal phase outside resolution range");
        const W ratio=exprel(z);
        const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
        const W over_q=-I*u*ratio;
        const W times_q=q*q*over_q;
        // S/q has a finite removable limit; TM only divides by nonzero eps.
        const W B=te?over_q:times_q/eps,D=te?times_q:eps*over_q;
        const W next_e=C*e+B*h,next_h=D*e+C*h;
        e=next_e;h=next_h;normalize();
        log_norm+=delta.imag();
        phase=std::remainder(phase+std::remainder(delta.real(),2*pi),2*pi);
    }
    const W sum=e+h/yi;
    if(!finite(sum)||std::abs(sum)==0)throw std::domain_error("oblique log entrance unresolved");
    const W r=(e-h/yi)/sum;
    const long double log_state=std::log(2.L)-log_norm-std::log(std::abs(sum));
    const bool defined=e_seed!=W{};
    const long double log_E=defined?log_state+std::log(std::abs(e_seed)):0;
    const long double phase_E=defined?std::remainder(phase-std::arg(sum)+std::arg(e_seed),2*pi):0;
    double log_T=-std::numeric_limits<double>::infinity(),T=0;
    if(kind==ExitWaveKind::Propagating){
        // Compute seed flux in logarithmic form to avoid unnecessary products.
        const long double log_flux=te?std::log(qe.real()):std::log(qe.real())+2*std::log(new_);
        log_T=narrow(2*log_state+log_flux-std::log(yi));
        T=narrow(std::exp(static_cast<long double>(log_T)));
    }
    const long double R=std::norm(r);
    if(!finite(r)||!std::isfinite(R)||R+T>1.L+1e-9L)
        throw std::runtime_error("oblique log passive normal power check failed");
    return {{narrow(r.real()),narrow(r.imag())},narrow(R),log_T,T,
        defined?narrow(log_E):-std::numeric_limits<double>::infinity(),narrow(phase_E),defined,kind};
}
}
