#include "toxal/physics/optical_uniaxial_log_stack.hpp"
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
W q_branch(W q2){
    if(!finite(q2))throw std::overflow_error("uniaxial longitudinal wavevector range");
    W q=std::sqrt(q2);
    // In the extraordinary dielectric evanescent regime, q² may have
    // negative imaginary part even with both passive tensor components.
    // Select decaying Im(q)>=0; do NOT conjugate q² to force a quadrant.
    if(q.imag()<0||(q.imag()==0&&q.real()<0))q=-q;
    return q;
}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("uniaxial stack result range");
    return static_cast<double>(x);
}
}
ObliqueLogStackResult uniaxial_dielectric_log_stack(double lambda,double ni,double ne,double s,
    Polarization p,std::span<const UniaxialDielectricLayer> layers){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||
       !(ne>0)||!std::isfinite(ne)||!(s>=0&&s<ni)||
       (p!=Polarization::te&&p!=Polarization::tm))
        throw std::invalid_argument("uniaxial stack requires finite positive exterior indices/wavelength and propagating incidence");
    for(const auto& l:layers){
        const auto t=l.epsilon_t,z=l.epsilon_z;
        if(!finite(W{t.real(),t.imag()})||!finite(W{z.real(),z.imag()})||
            !(t.real()>0)||!(z.real()>0)||t.imag()<0||z.imag()<0||
            !std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("uniaxial stack requires passive positive-real dielectric components and nonnegative finite width");
    }
    const bool te=p==Polarization::te;
    const long double sw=s,niw=ni,new_=ne,k=2*pi/static_cast<long double>(lambda),s2=sw*sw;
    const W qi=q_branch(W{(niw-sw)*(niw+sw)}),qe=q_branch(W{(new_-sw)*(new_+sw)});
    const long double yi=te?qi.real():niw*niw/qi.real();
    if(!(yi>0)||!std::isfinite(yi))throw std::overflow_error("uniaxial incident admittance range");
    const auto kind=ne>s?ExitWaveKind::Propagating:ne==s?ExitWaveKind::Critical:ExitWaveKind::Evanescent;
    const W e0=te?W{1}:qe,h0=te?qe:W{new_*new_};
    W e=e0,h=h0;long double lognorm=0,phase=0;
    auto normalize=[&]{
        const auto scale=std::max(std::abs(e),std::abs(h));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("uniaxial state range");
        e/=scale;h/=scale;lognorm+=std::log(scale);
    };
    normalize();
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W et{l.epsilon_t.real(),l.epsilon_t.imag()},ez{l.epsilon_z.real(),l.epsilon_z.imag()};
        const W q2=te?et-s2:et*((ez-s2)/ez),q=q_branch(q2);
        const long double u=k*l.thickness_m;
        const W delta=q*u,z=2.L*I*delta;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("uniaxial longitudinal phase outside supported resolution range");
        const W ratio=exprel(z),C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
        const W over=-I*u*ratio,times=q2*over;
        const W B=te?over:times/et,D=te?times:et*over;
        const W ee=C*e+B*h,hh=D*e+C*h;
        e=ee;h=hh;normalize();
        lognorm+=delta.imag();phase=std::remainder(phase+std::remainder(delta.real(),2*pi),2*pi);
    }
    const W sum=e+h/yi;const auto mag=std::abs(sum);
    if(!(mag>0)||!std::isfinite(mag))throw std::domain_error("uniaxial entrance state unresolved");
    const W r=(e-h/yi)/sum;
    const long double logstate=std::log(2.L)-lognorm-std::log(mag);
    const bool defined=e0!=W{};
    const long double logE=defined?logstate+std::log(std::abs(e0)):0;
    const long double phaseE=defined?std::remainder(phase-std::arg(sum)+std::arg(e0),2*pi):0;
    double logT=-std::numeric_limits<double>::infinity(),T=0;
    if(kind==ExitWaveKind::Propagating){
        const long double logflux=te?std::log(qe.real()):std::log(qe.real())+2*std::log(new_);
        logT=narrow(2*logstate+logflux-std::log(yi));T=narrow(std::exp(static_cast<long double>(logT)));
    }
    const long double R=std::norm(r);
    if(!finite(r)||!std::isfinite(R)||R+T>1.L+1e-9L)
        throw std::runtime_error("uniaxial passive normal power check failed");
    return {{narrow(r.real()),narrow(r.imag())},narrow(R),logT,T,
        defined?narrow(logE):-std::numeric_limits<double>::infinity(),narrow(phaseE),defined,kind};
}
}
