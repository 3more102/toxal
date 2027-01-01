#include "toxal/physics/optical_log_stack.hpp"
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
bool finite(W a){return std::isfinite(a.real())&&std::isfinite(a.imag());}
void positive(double x){if(!(x>0)||!std::isfinite(x))throw std::invalid_argument("log optical stack requires positive finite exterior index and wavelength");}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},s{1};
    for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);s+=t;}
    return s;
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("log optical stack result out of binary64 range");
    return static_cast<double>(x);
}
}
LogStackResult normal_incidence_log_stack(double wavelength,double incident,double exit,std::span<const Layer> layers){
    positive(wavelength);positive(incident);positive(exit);
    for(const auto& l:layers){
        if(!finite(W{l.index.real(),l.index.imag()})||l.index.real()<0||l.index.imag()<0||
            l.index==Complex{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("log optical stack requires passive nonzero index and nonnegative finite thickness");
    }
    const long double k=2*pi/static_cast<long double>(wavelength);
    W e{1},d{0,static_cast<long double>(exit)}; // electric and derivative / vacuum k
    long double log_norm=0,phase=0;
    // Normalize exterior before propagation too, to accommodate extreme
    // positive indices without losing the ratio in subsequent multiplications.
    auto renormalize=[&]{
        const auto scale=std::max(std::abs(e),std::abs(d));
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("log optical stack state unrepresentable");
        e/=scale;d/=scale;
        log_norm+=std::log(scale);
    };
    renormalize();
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()};
        const long double width=k*static_cast<long double>(l.thickness_m);
        const W delta=n*width;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("log optical stack phase outside supported finite resolution range");
        // exp(i delta) times backward state: bounded complex exponential
        // eliminates growing evanescent factors. The exprel limit retains
        // thin near-zero-index transmission even when Fresnel r rounds +/-1.
        const W z=2.L*I*delta;
        const W ratio=exprel(z);
        const W cos_scaled=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
        const W e_left=cos_scaled*e-width*ratio*d;
        const W d_left=n*n*width*ratio*e+cos_scaled*d;
        e=e_left;d=d_left;
        renormalize();
        log_norm+=delta.imag();
        phase=std::remainder(phase+std::remainder(delta.real(),2*pi),2*pi);
    }
    const W y=d/(I*static_cast<long double>(incident));
    const W den=e+y;
    const auto magnitude=std::abs(den);
    if(!(magnitude>0)||!std::isfinite(magnitude))throw std::domain_error("log optical stack singular entrance");
    const W r=(e-y)/den;
    const long double log_t=std::log(2.L)-log_norm-std::log(magnitude);
    const long double log_power=2*log_t+std::log(static_cast<long double>(exit))-std::log(static_cast<long double>(incident));
    const long double r_power=std::norm(r),t_power=std::exp(log_power);
    if(!finite(r)||!std::isfinite(log_power)||r_power+t_power>1.L+1e-9L)
        throw std::runtime_error("log optical stack passive power check failed");
    return {{narrow(r.real()),narrow(r.imag())},narrow(r_power),narrow(log_power),
            narrow(std::remainder(phase-std::arg(den),2*pi)),narrow(t_power)};
}
}
