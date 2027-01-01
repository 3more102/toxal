#include "toxal/physics/optical_log_frequency_sensitivity.hpp"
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
struct ExpRel{W v,d;};
// exprel(z) and derivative by two independent convergent series. Avoid
// subtracting nearly equal exp(z) and exprel(z) at z~0.
ExpRel exp_rel_small(W z){
    W t{1},sum{1},dt{.5L},ds{.5L};
    for(int j=1;j<=12;++j){
        t*=z/static_cast<long double>(j+1);sum+=t;
        dt*=z*static_cast<long double>(j+1)/(static_cast<long double>(j)*static_cast<long double>(j+2));ds+=dt;
    }
    return {sum,ds};
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("log frequency sensitivity result range");
    return static_cast<double>(x);
}
}
LogFrequencySensitivity normal_log_frequency_sensitivity(double lambda,double ni,double ne,
    std::span<const Layer> layers,std::span<const Complex> slopes){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||
       !(ne>0)||!std::isfinite(ne)||(!slopes.empty()&&slopes.size()!=layers.size()))
        throw std::invalid_argument("log frequency sensitivity requires finite positive exterior indices/wavelength and matching material slopes");
    for(const auto& l:layers)
        if(!finite(W{l.index.real(),l.index.imag()})||l.index.real()<0||l.index.imag()<0||
            l.index==Complex{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("log frequency sensitivity requires passive nonzero layers and nonnegative finite thickness");
    for(const auto& v:slopes)if(!finite(W{v.real(),v.imag()}))
        throw std::invalid_argument("log frequency sensitivity material slopes must be finite");
    const long double k=2*pi/static_cast<long double>(lambda);
    W e{1},d{0,static_cast<long double>(ne)},ep{},dp{},delta_sum{};
    auto normalize=[&]{
        const auto scale=std::max(std::abs(e),std::abs(d));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("log frequency primal state range");
        e/=scale;d/=scale;ep/=scale;dp/=scale;
        if(!finite(ep)||!finite(dp))throw std::overflow_error("log frequency tangent state range");
    };
    normalize();
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()},n2=n*n;
        const W dn=slopes.empty()?W{}:W{slopes[j-1].real(),slopes[j-1].imag()};
        const long double u=k*l.thickness_m;
        const W delta=n*u,z=2.L*I*delta,ddelta=(n+dn)*u;
        if(!finite(delta)||!finite(ddelta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("log frequency phase/tangent outside supported range");
        const W ez=std::exp(z),Cp=I*ddelta*ez;
        W C,U,Up;
        if(std::abs(z)<1e-3L){
            const auto rel=exp_rel_small(z);
            C=1.L+z*rel.v/2.L;U=u*rel.v;
            // du/d(log w)=u; dz/d(log w)=2 i ddelta.
            Up=u*(rel.v+rel.d*2.L*I*ddelta);
        }else{
            C=(1.L+ez)/2.L;U=(ez-1.L)/(2.L*I*n);
            Up=(ddelta*ez-U*dn)/n;
        }
        const W D=n2*U,Dp=2.L*n*dn*U+n2*Up;
        const W ee=C*e-U*d,dd=D*e+C*d;
        const W eep=C*ep-U*dp+Cp*e-Up*d,ddp=D*ep+C*dp+Dp*e+Cp*d;
        e=ee;d=dd;ep=eep;dp=ddp;normalize();
        delta_sum+=ddelta;
        if(!finite(delta_sum))throw std::overflow_error("log frequency accumulated tangent range");
    }
    const W y=d/(I*static_cast<long double>(ni)),yp=dp/(I*static_cast<long double>(ni));
    const W den=e+y,denp=ep+yp;
    if(!finite(den)||std::abs(den)==0)throw std::domain_error("log frequency entrance unresolved");
    const W r=(e-y)/den,rp=(ep-yp-r*denp)/den;
    if(!finite(r)||std::norm(r)>1.L+1e-9L)throw std::runtime_error("log frequency passive reflection check failed");
    const W logder=I*delta_sum-denp/den;
    return {{narrow(rp.real()),narrow(rp.imag())},narrow(2*std::real(std::conj(r)*rp)),
        narrow(2*logder.real()),narrow(logder.imag())};
}
}
