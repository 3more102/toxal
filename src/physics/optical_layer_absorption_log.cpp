#include "toxal/physics/optical_layer_absorption_log.hpp"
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
constexpr long double neginf=-std::numeric_limits<long double>::infinity();
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},s{1};for(int j=1;j<=12;++j){t*=z/static_cast<long double>(j+1);s+=t;}
    return s;
}
struct State {W e,d;long double logscale;};
State normalize(W e,W d){
    const long double s=std::max(std::abs(e),std::abs(d));
    if(!(s>0)||!std::isfinite(s))throw std::overflow_error("layer absorption state range");
    return {e/s,d/s,std::log(s)};
}
State backward(const State& r,W n,long double u){
    const W delta=n*u,z=2.L*I*delta,ratio=exprel(z);
    const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
    const W U=u*ratio;
    return normalize(C*r.e-U*r.d,n*n*U*r.e+C*r.d);
}
double narrow(long double v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())throw std::overflow_error("layer absorption output range");
    return static_cast<double>(v);
}
long double log_abs_squared(W v){
    const long double a=std::abs(v);return a==0?neginf:2*std::log(a);
}
long double log_add(long double a,long double b){
    if(a==neginf)return b;
    if(b==neginf)return a;
    const long double m=std::max(a,b);return m+std::log1p(std::exp(std::min(a,b)-m));
}
struct MomentLogs{long double plus,minus;};
// exp(-x)*(sinhc(x) +/- sinc(y)), x=Im(n)u >=0, y=Re(n)u.
// Form the small difference as a positive series with a factored x²+y².
MomentLogs moments(long double x,long double y){
    const long double J=x==0?1.L:-std::expm1(-2*x)/(2*x);
    const long double C=std::exp(-x)*(y==0?1.L:std::sin(y)/y);
    const long double plus=J+C;
    if(!(plus>0))throw std::domain_error("layer absorption even moment unresolved");
    long double minus_log;
    if(std::max(x,std::abs(y))<1e-3L){
        const auto h=std::hypot(x,y),xx=x*x,yy=y*y;
        if(!(h>0))throw std::domain_error("layer absorption odd moment unresolved");
        minus_log=-x+2*std::log(h)+std::log(1.L/6+(xx-yy)/120+(xx*xx-xx*yy+yy*yy)/5040);
    }else{
        const auto minus=J-C;
        if(!(minus>0))throw std::domain_error("layer absorption odd moment unresolved");
        minus_log=std::log(minus);
    }
    return {std::log(plus),minus_log};
}
struct LayerState {State center;long double full_scale{},u{},x{},y{};};
}
LayerAbsorptionProfile normal_incidence_layer_absorption_log(double lambda,double ni,double ne,
    std::span<const Layer> layers){
    LayerAbsorptionProfile out;
    // Reuse independently established nominal response and its validation.
    out.response=normal_incidence_log_stack(lambda,ni,ne,layers);
    const long double k=2*pi/static_cast<long double>(lambda);
    std::vector<LayerState> states(layers.size());
    auto r=normalize(W{1},W{0,static_cast<long double>(ne)});
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()};
        const long double u=k*l.thickness_m;
        auto mid=backward(r,n,u/2);
        auto left=backward(r,n,u);
        states[j-1]={mid,left.logscale,u,n.imag()*u,n.real()*u};
        r=left;
    }
    const W den=r.e+r.d/(I*static_cast<long double>(ni));
    const long double absden=std::abs(den);
    if(!(absden>0)||!std::isfinite(absden))throw std::domain_error("layer absorption entrance unresolved");
    long double log_g=std::log(2.L)-std::log(absden),sum=0;
    out.layers.resize(layers.size());
    for(std::size_t j=0;j<layers.size();++j){
        const auto& l=layers[j];const auto& p=states[j];
        const W n{l.index.real(),l.index.imag()};
        if(l.thickness_m==0||n.real()==0||n.imag()==0)
            out.layers[j]={0,-std::numeric_limits<double>::infinity()};
        else{
            const auto m=moments(p.x,p.y);
            // Midpoint parity: cross integral of cos(n*x) and sin(n*x)
            // vanishes (even*odd). Both contributions are nonnegative.
            const auto ec=log_abs_squared(p.center.e)+m.plus;
            const auto dc=log_abs_squared(p.center.d)+m.minus-2*std::log(std::abs(n));
            // 2 log|g_center| + x = 2 log|g_left| +
            // 2(log scale_half - log scale_full); cancel opacity
            // algebraically rather than numerically subtracting huge x.
            const long double log_a=std::log(n.real())+std::log(n.imag())+std::log(p.u)
                -std::log(static_cast<long double>(ni))+2*(log_g+p.center.logscale-p.full_scale)+log_add(ec,dc);
            const long double fraction=std::exp(log_a);
            out.layers[j]={narrow(fraction),narrow(log_a)};sum+=fraction;
        }
        log_g-=p.x+p.full_scale;
    }
    const long double residual=1.L-out.response.reflectance-out.response.transmittance-sum;
    if(!std::isfinite(sum)||std::abs(residual)>1e-8L)
        throw std::runtime_error("layer absorption power ledger failed");
    out.summed_absorption=narrow(sum);out.power_balance_residual=narrow(residual);
    return out;
}
}
