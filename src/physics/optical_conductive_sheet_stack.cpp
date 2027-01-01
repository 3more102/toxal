#include "toxal/physics/optical_conductive_sheet_stack.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
constexpr W I{0,1};
constexpr long double pi=std::numbers::pi_v<long double>,N=-std::numeric_limits<long double>::infinity();
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
W wide(Complex z){return {z.real(),z.imag()};}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
struct State{W e,h;long double logscale;};
State normalize(W e,W h){
    const auto a=std::max(std::abs(e),std::abs(h));
    if(!(a>0)||!std::isfinite(a))throw std::overflow_error("conductive sheet state range");
    return {e/a,h/a,std::log(a)};
}
State backward(const State&r,W n,long double u){
    const W z=2.L*I*n*u,ratio=exprel(z);
    const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
    const W U=-I*u*ratio;
    return normalize(C*r.e+U*r.h,n*n*U*r.e+C*r.h);
}
long double logw(W z){const auto a=std::abs(z);return a==0?N:2*std::log(a);}
long double add(long double a,long double b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("conductive sheet output range");
    return static_cast<double>(x);
}
struct Moments{long double plus,minus_over_n2;};
Moments moments(long double x,long double y,long double u,long double nabs){
    const long double a=x==0?1.L:-std::expm1(-2*x)/(2*x),b=std::exp(-x)*(y==0?1.L:std::sin(y)/y);
    if(!(a+b>0))throw std::domain_error("conductive stack even volume moment unresolved");
    long double odd;
    if(std::max(x,std::abs(y))<1e-3L){
        const long double xx=x*x,yy=y*y;
        odd=-x+2*std::log(u)+std::log(1.L/6+(xx-yy)/120+(xx*xx-xx*yy+yy*yy)/5040);
    }else{
        if(!(a-b>0))throw std::domain_error("conductive stack odd volume moment unresolved");
        odd=std::log(a-b)-2*std::log(nabs);
    }
    return {std::log(a+b),odd};
}
struct Stored{State state;long double full_scale{},u{},x{},y{};};
}
ConductiveSheetStackResult normal_incidence_conductive_sheet_stack(double lambda,double ni,double ne,
    std::span<const SheetStackElement> elements){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||!(ne>0)||!std::isfinite(ne))
        throw std::invalid_argument("conductive sheet stack requires finite positive wavelength and exterior indices");
    const long double k=2*pi/static_cast<long double>(lambda);
    auto r=normalize(W{1},W{static_cast<long double>(ne)});
    long double lognorm=r.logscale,phase=0;
    std::vector<Stored> stored(elements.size());
    for(std::size_t j=elements.size();j>0;--j){
        if(const auto*l=std::get_if<Layer>(&elements[j-1])){
            const W n=wide(l->index);
            if(!finite(n)||n.real()<0||n.imag()<0||n==W{}||!std::isfinite(l->thickness_m)||l->thickness_m<0)
                throw std::invalid_argument("conductive sheet stack requires passive nonzero bulk index and finite nonnegative width");
            if(l->thickness_m==0)continue;
            const long double u=k*l->thickness_m;const W delta=n*u;
            if(!finite(delta)||std::abs(delta.real())>1e8L)
                throw std::domain_error("conductive sheet stack phase outside resolution range");
            const auto mid=backward(r,n,u/2),left=backward(r,n,u);
            stored[j-1]={mid,left.logscale,u,delta.imag(),delta.real()};
            r=left;lognorm+=left.logscale+delta.imag();
            phase=std::remainder(phase+std::remainder(delta.real(),2*pi),2*pi);
        }else{
            const W g=wide(std::get<ConductiveOpticalSheet>(elements[j-1]).normalized_admittance);
            if(!finite(g)||g.real()<0)throw std::invalid_argument("conductive sheet must have finite passive surface admittance");
            const auto left=normalize(r.e,r.h+g*r.e);
            stored[j-1]={left,left.logscale,0,0,0};r=left;lognorm+=left.logscale;
        }
    }
    const W den=r.e+r.h/static_cast<long double>(ni);
    const auto mag=std::abs(den);
    if(!(mag>0)||!std::isfinite(mag))throw std::domain_error("conductive sheet entrance unresolved");
    W reflect=(r.e-r.h/static_cast<long double>(ni))/den;
    const long double logT=2*(std::log(2.L)-lognorm-std::log(mag))+std::log(static_cast<long double>(ne))-std::log(static_cast<long double>(ni));
    ConductiveSheetStackResult out;
    out.response={{narrow(reflect.real()),narrow(reflect.imag())},narrow(std::norm(reflect)),narrow(logT),
        narrow(std::remainder(phase-std::arg(den),2*pi)),narrow(std::exp(logT))};
    long double log_g=std::log(2.L)-std::log(mag),total=0;
    out.absorbed.resize(elements.size());
    for(std::size_t j=0;j<elements.size();++j){
        const auto& v=stored[j];long double logA=N;
        if(const auto*l=std::get_if<Layer>(&elements[j])){
            const W n=wide(l->index);
            if(l->thickness_m>0&&n.real()>0&&n.imag()>0){
                const auto m=moments(v.x,v.y,v.u,std::abs(n));
                const auto weighted=add(logw(v.state.e)+m.plus,logw(v.state.h)+m.minus_over_n2);
                logA=std::log(n.real())+std::log(n.imag())+std::log(v.u)-std::log(static_cast<long double>(ni))
                    +2*(log_g+v.state.logscale-v.full_scale)+weighted;
            }
        }else{
            const W g=wide(std::get<ConductiveOpticalSheet>(elements[j]).normalized_admittance);
            if(g.real()>0)logA=std::log(g.real())-std::log(static_cast<long double>(ni))+2*log_g+logw(v.state.e);
        }
        if(logA==N)out.absorbed[j]={0,-std::numeric_limits<double>::infinity()};
        else{const long double a=std::exp(logA);out.absorbed[j]={narrow(a),narrow(logA)};total+=a;}
        log_g-=v.x+v.full_scale;
    }
    const long double residual=1.L-out.response.reflectance-out.response.transmittance-total;
    if(!std::isfinite(total)||std::abs(residual)>1e-8L)
        throw std::runtime_error("conductive sheet stack power ledger failed");
    out.summed_absorption=narrow(total);out.power_balance_residual=narrow(residual);
    return out;
}
}
