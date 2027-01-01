#include "toxal/physics/optical_circular_polarization_log.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
constexpr W I{0,1};
constexpr long double N=-std::numeric_limits<long double>::infinity(),pi=std::numbers::pi_v<long double>;
W wide(Complex z){return {z.real(),z.imag()};}
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
long double add(long double a,long double b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
double narrow(long double x){
    if(x==N)return -std::numeric_limits<double>::infinity();
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("circular polarization output range");
    return static_cast<double>(x);
}
long double logamp(W z){const auto a=std::abs(z);return a==0?N:std::log(a);}
PolarizedLogPower polarization(long double lp,long double lm,long double pp,long double pm){
    if(lp==N&&lm==N)return {0,-std::numeric_limits<double>::infinity(),0,0,0,false};
    const auto logI=add(2*lp,2*lm);
    // Normalize *before* exponentiation, so even two opaque channels
    // produce a well-defined Stokes vector without dividing underflowed I.
    const W bp=lp==N?W{}:std::polar(std::exp(lp-logI/2),std::remainder(pp,2*pi));
    const W bm=lm==N?W{}:std::polar(std::exp(lm-logI/2),std::remainder(pm,2*pi));
    // Use a second normalization for robustness when logI is enormous:
    // subtracting half the long-double log can lose the last logsum bit.
    const auto sum=std::norm(bp)+std::norm(bm);
    if(!(sum>0)||!std::isfinite(sum))throw std::overflow_error("circular polarization normalization range");
    const W z=bp*std::conj(bm);
    return {narrow(std::exp(logI)),narrow(logI),narrow(2*z.real()/sum),
        narrow(-2*z.imag()/sum),narrow((std::norm(bp)-std::norm(bm))/sum),true};
}
long double log_absorption(const LayerAbsorptionProfile&p){
    long double a=N;for(const auto& l:p.layers)a=add(a,l.log_absorbed_fraction);return a;
}
void dielectric(Complex e){
    if(!finite(wide(e))||!(e.real()>0)||e.imag()<0)
        throw std::invalid_argument("circular stack requires passive positive-real eigenpermittivities");
}
}
CircularPolarizationResult normal_circular_polarization_log_stack(double lambda,double ni,double ne,
    std::span<const CircularDielectricLayer> layers,Complex Ex,Complex Ey){
    W x=wide(Ex),y=wide(Ey);
    const auto scale=std::max(std::abs(x),std::abs(y));
    if(!finite(x)||!finite(y)||!(scale>0)||!std::isfinite(scale))
        throw std::invalid_argument("circular stack requires finite nonzero incident Jones input");
    x/=scale;y/=scale;const auto norm=std::sqrt(std::norm(x)+std::norm(y));x/=norm;y/=norm;
    const long double root2=std::sqrt(2.L);
    const W ap=(x-I*y)/root2,am=(x+I*y)/root2;
    const long double lp=logamp(ap),lm=logamp(am);
    std::vector<Layer> plus,minus;plus.reserve(layers.size());minus.reserve(layers.size());
    for(const auto&l:layers){
        dielectric(l.epsilon_plus);dielectric(l.epsilon_minus);
        if(!std::isfinite(l.thickness_m)||l.thickness_m<0)throw std::invalid_argument("circular stack width invalid");
        plus.push_back({passive_index(l.epsilon_plus),l.thickness_m});
        minus.push_back({passive_index(l.epsilon_minus),l.thickness_m});
    }
    const auto p=normal_incidence_layer_absorption_log(lambda,ni,ne,plus);
    const auto m=normal_incidence_layer_absorption_log(lambda,ni,ne,minus);
    CircularPolarizationResult out;out.plus=p.response;out.minus=m.response;
    out.transmission=polarization(lp+static_cast<long double>(p.response.log_transmittance)/2,
        lm+static_cast<long double>(m.response.log_transmittance)/2,
        std::arg(ap)+p.response.transmission_phase_rad,std::arg(am)+m.response.transmission_phase_rad);
    out.reflection=polarization(lp+logamp(wide(p.response.reflection)),lm+logamp(wide(m.response.reflection)),
        std::arg(ap)+std::arg(wide(p.response.reflection)),std::arg(am)+std::arg(wide(m.response.reflection)));
    const long double logA=add(2*lp+log_absorption(p),2*lm+log_absorption(m));
    const long double A=std::exp(logA);
    const long double residual=1.L-out.transmission.power-out.reflection.power-A;
    if(!std::isfinite(A)||std::abs(residual)>1e-8L)
        throw std::runtime_error("circular polarization energy ledger failed");
    out.absorptance=narrow(A);out.log_absorptance=narrow(logA);out.power_balance_residual=narrow(residual);
    return out;
}
}
