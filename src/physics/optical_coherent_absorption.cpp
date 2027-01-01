#include "toxal/physics/optical_coherent_absorption.hpp"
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
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
struct State{W e,d;long double logscale;};
State normalize(W e,W d){
    const auto scale=std::max(std::abs(e),std::abs(d));
    if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("coherent absorption state range");
    return {e/scale,d/scale,std::log(scale)};
}
State backward(const State&r,W n,long double u){
    const W z=2.L*I*n*u,ratio=exprel(z);
    const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
    const W U=u*ratio;
    return normalize(C*r.e-U*r.d,n*n*U*r.e+C*r.d);
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())throw std::overflow_error("coherent absorption output range");
    return static_cast<double>(x);
}
struct MomentLogs{long double plus,minus_over_n2;};
MomentLogs moments(long double x,long double y,long double u,long double nabs){
    const long double J=x==0?1.L:-std::expm1(-2*x)/(2*x),C=std::exp(-x)*(y==0?1.L:std::sin(y)/y);
    if(!(J+C>0))throw std::domain_error("coherent absorption even moment unresolved");
    long double odd;
    if(std::max(x,std::abs(y))<1e-3L){
        const auto xx=x*x,yy=y*y;
        odd=-x+2*std::log(u)+std::log(1.L/6+(xx-yy)/120+(xx*xx-xx*yy+yy*yy)/5040);
    }else{
        if(!(J-C>0))throw std::domain_error("coherent absorption odd moment unresolved");
        odd=std::log(J-C)-2*std::log(nabs);
    }
    return {std::log(J+C),odd};
}
struct Midpoint{State mid;long double full_scale{},u{},x{},y{};};
struct Features{W even{},odd{};};
W feature(W field,long double logweight,long double phase){
    const auto mag=std::abs(field);
    if(mag==0)return {};
    const long double logmag=logweight+std::log(mag);
    const auto amp=std::exp(logmag);
    if(!std::isfinite(amp))throw std::overflow_error("coherent absorption feature range");
    return std::polar(amp,std::remainder(phase+std::arg(field),2*pi));
}
std::vector<Features> directional(double lambda,double ni,double ne,std::span<const Layer> layers){
    const long double k=2*pi/static_cast<long double>(lambda);
    auto right=normalize(W{1},W{0,static_cast<long double>(ne)});
    std::vector<Midpoint> m(layers.size());
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()};const long double u=k*l.thickness_m;
        const auto mid=backward(right,n,u/2),left=backward(right,n,u);
        m[j-1]={mid,left.logscale,u,n.imag()*u,n.real()*u};
        right=left;
    }
    const W den=right.e+right.d/(I*static_cast<long double>(ni));
    if(!(std::abs(den)>0))throw std::domain_error("coherent absorption entrance unresolved");
    long double log_g=std::log(2.L)-std::log(std::abs(den)),phase=-std::arg(den);
    std::vector<Features> out(layers.size());
    for(std::size_t j=0;j<layers.size();++j){
        const auto& l=layers[j];const auto& v=m[j];const W n{l.index.real(),l.index.imag()};
        if(l.thickness_m!=0&&n.real()>0&&n.imag()>0){
            const auto mm=moments(v.x,v.y,v.u,std::abs(n));
            const long double pref=(std::log(n.real())+std::log(n.imag())+std::log(v.u)-std::log(static_cast<long double>(ni)))/2;
            // sqrt(exp(x)) cancels midpoint decay exp(-x/2) exactly.
            const auto common=log_g+v.mid.logscale-v.full_scale+pref;
            const auto midphase=std::remainder(phase+std::remainder(v.y/2,2*pi),2*pi);
            out[j]={feature(v.mid.e,common+mm.plus/2,midphase),feature(v.mid.d,common+mm.minus_over_n2/2,midphase)};
        }
        log_g-=v.x+v.full_scale;
        phase=std::remainder(phase+std::remainder(v.y,2*pi),2*pi);
    }
    return out;
}
// Incremental complex QR of a matrix with two columns. Each appended row
// is a positive field-energy feature. Second diagonal avoids subtracting
// almost equal Gram products in the minimum eigenvalue.
struct QR{
    long double a{},d{};W b{};
    void add(W l,W r){
        const auto h=std::hypot(a,std::abs(l));
        if(h==0){d=std::hypot(d,std::abs(r));return;}
        const W top=(a/h)*b+(std::conj(l)/h)*r,bot=-(l/h)*b+(a/h)*r;
        a=h;b=top;d=std::hypot(d,std::abs(bot));
    }
    long double left()const{return a*a;}
    long double right()const{return std::norm(b)+d*d;}
    W cross()const{return a*b;}
    CoherentAbsorptionMatrix result()const{
        const auto c=cross();return {narrow(left()),narrow(right()),{narrow(c.real()),narrow(c.imag())}};
    }
};
W widen(Complex z){return {z.real(),z.imag()};}
W normal_t(const LogStackResult&r){return std::polar(std::exp(static_cast<long double>(r.log_transmittance)/2),static_cast<long double>(r.transmission_phase_rad));}
}
CoherentAbsorptionResult normal_incidence_coherent_absorption(double lambda,double ni,double ne,
    std::span<const Layer> layers){
    CoherentAbsorptionResult out;
    out.left_response=normal_incidence_log_stack(lambda,ni,ne,layers);
    std::vector<Layer> reversed(layers.rbegin(),layers.rend());
    out.right_response=normal_incidence_log_stack(lambda,ne,ni,reversed);
    const auto L=directional(lambda,ni,ne,layers),R=directional(lambda,ne,ni,reversed);
    QR total;
    out.layers.reserve(layers.size());
    for(std::size_t j=0;j<layers.size();++j){
        auto a=L[j],b=R[layers.size()-1-j];
        // Right incidence is evaluated in a reversed coordinate; odd field
        // derivative changes sign in the common physical coordinate.
        b.odd=-b.odd;
        QR local;local.add(a.even,b.even);local.add(a.odd,b.odd);
        total.add(a.even,b.even);total.add(a.odd,b.odd);
        out.layers.push_back(local.result());
    }
    out.total=total.result();
    const auto A=total.left(),D=total.right();const auto B=total.cross();
    const long double largest=(A+D+std::hypot(A-D,2*std::abs(B)))/2;
    // Cauchy-Binet: det(F^*F)=(r00*r11)^2, no Gram cancellation.
    const long double smallest=largest==0?0:std::pow(total.a/std::sqrt(largest)*total.d,2);
    const W rL=widen(out.left_response.reflection),rR=widen(out.right_response.reflection);
    const W tL=normal_t(out.left_response),tR=normal_t(out.right_response);
    const long double reciprocity=std::abs(tL-tR);
    const long double residual=std::max({std::abs(A-(1-std::norm(rL)-std::norm(tL))),
        std::abs(D-(1-std::norm(rR)-std::norm(tR))),std::abs(B+std::conj(rL)*tR+std::conj(tL)*rR)});
    if(!std::isfinite(largest)||largest>1.L+1e-8L||smallest>largest+1e-8L||residual>1e-8L||reciprocity>1e-8L)
        throw std::runtime_error("coherent absorption passive reciprocal scattering ledger failed");
    out.min_absorption=narrow(smallest);out.max_absorption=narrow(largest);
    out.reciprocity_residual=narrow(reciprocity);out.scattering_ledger_residual=narrow(residual);
    return out;
}
}
