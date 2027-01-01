#include "toxal/physics/optical_oblique_log_sensitivity.hpp"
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
W q_of(W n,long double s){
    const W q2=(n-s)*(n+s);
    if(!finite(q2))throw std::overflow_error("oblique sensitivity longitudinal wavevector range");
    return std::sqrt(W{q2.real(),std::abs(q2.imag())});
}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("oblique sensitivity result range");
    return static_cast<double>(x);
}
}
ObliqueLogThicknessSensitivity oblique_log_thickness_sensitivity(double lambda,double ni,double ne,double s,
    Polarization p,std::span<const Layer> layers,std::size_t selected){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||
       !(ne>0)||!std::isfinite(ne)||!(s>=0&&s<ni)||selected>=layers.size()||
       (p!=Polarization::te&&p!=Polarization::tm))
        throw std::invalid_argument("oblique sensitivity requires positive finite wavelength/indices, propagating incidence and valid selected layer");
    for(const auto& l:layers)
        if(!finite(W{l.index.real(),l.index.imag()})||l.index.real()<0||l.index.imag()<0||
            l.index==Complex{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("oblique sensitivity requires passive nonzero layers and nonnegative finite thickness");
    const bool te=p==Polarization::te;
    const long double niw=ni,new_=ne,sw=s,k=2*pi/static_cast<long double>(lambda);
    const W qi=q_of(W{niw},sw),qe=q_of(W{new_},sw);
    const long double yi=te?qi.real():niw*niw/qi.real();
    if(!(yi>0)||!std::isfinite(yi))throw std::overflow_error("oblique sensitivity incident admittance range");
    const auto kind=ne>s?ExitWaveKind::Propagating:ne==s?ExitWaveKind::Critical:ExitWaveKind::Evanescent;
    const W e_seed=te?W{1}:qe,h_seed=te?qe:W{new_*new_};
    W e=e_seed,h=h_seed,ep{},hp{},active_q{};
    auto normalize=[&]{
        const auto scale=std::max(std::abs(e),std::abs(h));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("oblique sensitivity state range");
        // Freeze positive nominal gauge: tangent and nominal share scale.
        e/=scale;h/=scale;ep/=scale;hp/=scale;
        if(!finite(ep)||!finite(hp))throw std::overflow_error("oblique sensitivity tangent range");
    };
    normalize();
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];const bool active=j-1==selected;
        if(l.thickness_m==0&&!active)continue;
        const W n{l.index.real(),l.index.imag()},eps=n*n,q=q_of(n,sw);
        const long double u=k*l.thickness_m;
        const W delta=q*u,z=2.L*I*delta;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("oblique sensitivity longitudinal phase outside supported range");
        const W ez=std::exp(z),ratio=exprel(z);
        const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+ez)/2.L;
        const W over=-I*u*ratio,times=q*q*over;
        const W B=te?over:times/eps,D=te?times:eps*over;
        const W next_e=C*e+B*h,next_h=D*e+C*h;
        W next_ep=C*ep+B*hp,next_hp=D*ep+C*hp;
        if(active){
            // Derivative of exp(i*q*u)-scaled backward matrix:
            // C'=i*q*exp(2iq*u), (S/q)'=-i*exp(2iq*u).
            // All remain finite at q=0; only TM epsilon must be nonzero.
            const W Cp=I*q*ez,overp=-I*ez,timesp=q*q*overp;
            const W Bp=te?overp:timesp/eps,Dp=te?timesp:eps*overp;
            next_ep+=Cp*e+Bp*h;next_hp+=Dp*e+Cp*h;active_q=q;
        }
        e=next_e;h=next_h;ep=next_ep;hp=next_hp;normalize();
    }
    const W y=h/yi,yp=hp/yi,den=e+y,denp=ep+yp;
    if(!finite(den)||std::abs(den)==0)throw std::domain_error("oblique sensitivity entrance unresolved");
    const W r=(e-y)/den,rp=(ep-yp-r*denp)/den;
    if(!finite(r)||std::norm(r)>1.L+1e-9L)throw std::runtime_error("oblique sensitivity passive reflection check failed");
    const W logder=I*active_q-denp/den;
    const bool power=kind==ExitWaveKind::Propagating,tangential=e_seed!=W{};
    return {{narrow(rp.real()),narrow(rp.imag())},narrow(2*std::real(std::conj(r)*rp)),
        power?narrow(2*logder.real()):0.,tangential?narrow(logder.real()):0.,
        tangential?narrow(logder.imag()):0.,power,tangential,kind};
}
}
