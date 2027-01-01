#include "toxal/physics/optical_log_sensitivity.hpp"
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
bool finite(W v){return std::isfinite(v.real())&&std::isfinite(v.imag());}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int j=1;j<=12;++j){t*=z/static_cast<long double>(j+1);sum+=t;}
    return sum;
}
double narrow(long double v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("optical log sensitivity out of binary64 range");
    return static_cast<double>(v);
}
}
LogThicknessSensitivity normal_log_thickness_sensitivity(double lambda,double ni,double ne,
        std::span<const Layer> layers,std::size_t selected){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||
       !(ne>0)||!std::isfinite(ne)||selected>=layers.size())
        throw std::invalid_argument("log optical sensitivity requires finite positive exterior indices/wavelength and valid layer index");
    for(const auto& l:layers)
        if(!finite(W{l.index.real(),l.index.imag()})||l.index.real()<0||l.index.imag()<0||
           l.index==Complex{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("log optical sensitivity requires passive nonzero layer and nonnegative finite thickness");
    const long double k=2*pi/static_cast<long double>(lambda);
    W e{1},d{0,static_cast<long double>(ne)},ep{},dp{};
    auto normalize=[&]{
        const long double scale=std::max(std::abs(e),std::abs(d));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("log sensitivity primal state range");
        // The positive scale is a fixed nominal gauge for differentiation,
        // not a differentiable operation: primal and tangent share it.
        e/=scale;d/=scale;ep/=scale;dp/=scale;
        if(!finite(ep)||!finite(dp))throw std::overflow_error("log sensitivity tangent state range");
    };
    normalize();
    W n_active{};
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];const bool active=j-1==selected;
        if(l.thickness_m==0&&!active)continue;
        const W n{l.index.real(),l.index.imag()},n2=n*n;
        const long double u=k*l.thickness_m;
        const W delta=n*u,z=2.L*I*delta;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("log sensitivity phase outside supported resolution range");
        const W ez=std::exp(z),ratio=exprel(z);
        const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+ez)/2.L;
        const W U=u*ratio;
        const W next_e=C*e-U*d,next_d=n2*U*e+C*d;
        W next_ep=C*ep-U*dp,next_dp=n2*U*ep+C*dp;
        if(active){
            // C=(1+exp(2 i n u))/2, U=(exp(2 i n u)-1)/(2 i n).
            // C'=i*n*exp(2 i n u), U'=exp(2 i n u), including u=0.
            const W Cp=I*n*ez,Up=ez;
            next_ep+=Cp*e-Up*d;
            next_dp+=n2*Up*e+Cp*d;
            n_active=n;
        }
        e=next_e;d=next_d;ep=next_ep;dp=next_dp;
        normalize();
    }
    const W y=d/(I*static_cast<long double>(ni)),yp=dp/(I*static_cast<long double>(ni));
    const W den=e+y,denp=ep+yp;
    if(std::abs(den)==0||!finite(den))throw std::domain_error("log sensitivity unresolved entrance state");
    const W r=(e-y)/den,ratio=denp/den,rp=(ep-yp-r*denp)/den;
    if(!finite(r)||std::norm(r)>1.L+1e-9L)
        throw std::runtime_error("log sensitivity passive reflection check failed");
    // The factored physical transmission t contains exp(i*n_active*u).
    // Its complex logarithmic derivative is i*n_active-den'/den.
    const W log_derivative=I*n_active-ratio;
    return {{narrow(rp.real()),narrow(rp.imag())},
        narrow(2*std::real(std::conj(r)*rp)),narrow(2*log_derivative.real()),
        narrow(log_derivative.imag())};
}
}
