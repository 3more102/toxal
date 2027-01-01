#include "toxal/physics/optical_rotated_birefringent_log.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
using Vec=std::array<W,2>;
constexpr W I{0,1};
constexpr long double pi=std::numbers::pi_v<long double>,N=-std::numeric_limits<long double>::infinity();
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
W wide(Complex z){return {z.real(),z.imag()};}
double narrow(long double x){
    if(x==N)return -std::numeric_limits<double>::infinity();
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("rotated stack output range");
    return static_cast<double>(x);
}
long double add(long double a,long double b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
long double logamp(W z){const auto a=std::abs(z);return a==0?N:std::log(a);}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int j=1;j<=12;++j){t*=z/static_cast<long double>(j+1);sum+=t;}
    return sum;
}
struct Mode {W C,B,D;long double re,im;};
Mode mode(W n,long double u){
    const W delta=n*u,z=2.L*I*delta;
    if(!finite(delta)||std::abs(delta.real())>1e8L)
        throw std::domain_error("rotated stack phase outside supported resolution range");
    const W ratio=exprel(z),C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L,B=-I*u*ratio;
    return {C,B,n*n*B,delta.real(),delta.imag()};
}
struct Column {Vec e,h;long double logscale;};
void normalize(Column&v){
    const auto a=std::max({std::abs(v.e[0]),std::abs(v.e[1]),std::abs(v.h[0]),std::abs(v.h[1])});
    if(!(a>0)||!std::isfinite(a))throw std::overflow_error("rotated stack column unresolved");
    for(std::size_t i=0;i<2;++i){v.e[i]/=a;v.h[i]/=a;}
    v.logscale+=std::log(a);
}
Vec local(Vec v,long double c,long double s){return {c*v[0]+s*v[1],-s*v[0]+c*v[1]};}
Vec lab(Vec v,long double c,long double s){return {c*v[0]-s*v[1],s*v[0]+c*v[1]};}
void apply(Column&v,const std::array<Mode,2>&m,long double c,long double s){
    auto e=local(v.e,c,s),h=local(v.h,c,s);
    std::array<long double,2> scale{},g{};
    long double common=N;
    for(std::size_t j=0;j<2;++j){
        scale[j]=std::max(std::abs(e[j]),std::abs(h[j]));
        g[j]=scale[j]>0?std::log(scale[j])+m[j].im:N;
        common=std::max(common,g[j]);
    }
    if(!std::isfinite(common))throw std::overflow_error("rotated stack empty column");
    for(std::size_t j=0;j<2;++j){
        if(scale[j]==0){e[j]=h[j]=W{};continue;}
        e[j]/=scale[j];h[j]/=scale[j];
        // Common positive factor per column. If one eigenmode is absent,
        // do not normalize by the unrelated opaque mode.
        const W factor=std::polar(std::exp(g[j]-common),-std::remainder(m[j].re,2*pi));
        const W ee=factor*(m[j].C*e[j]+m[j].B*h[j]);
        const W hh=factor*(m[j].D*e[j]+m[j].C*h[j]);e[j]=ee;h[j]=hh;
    }
    v.e=lab(e,c,s);v.h=lab(h,c,s);v.logscale+=common;normalize(v);
}
PolarizedLogPower polarized(long double lx,long double ly,long double px,long double py){
    if(lx==N&&ly==N)return {0,-std::numeric_limits<double>::infinity(),0,0,0,false};
    const auto logI=add(2*lx,2*ly),g=std::max(lx,ly);
    const W x=lx==N?W{}:std::polar(std::exp(lx-g),px);
    const W y=ly==N?W{}:std::polar(std::exp(ly-g),py);
    const auto norm=std::norm(x)+std::norm(y);const W cor=x*std::conj(y);
    if(!(norm>0)||!std::isfinite(norm))throw std::overflow_error("rotated stack Jones normalization unresolved");
    return {narrow(std::exp(logI)),narrow(logI),narrow((std::norm(x)-std::norm(y))/norm),
        narrow(2*cor.real()/norm),narrow(-2*cor.imag()/norm),true};
}
void dielectric(Complex e){
    if(!finite(wide(e))||!(e.real()>0)||e.imag()<0)
        throw std::invalid_argument("rotated stack requires passive positive-real dielectric eigenvalues");
}
}
RotatedStackResult normal_rotated_birefringent_log_stack(double lambda,double ni,double ne,
    std::span<const RotatedDielectricLayer> layers,Complex Ex,Complex Ey){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||!(ne>0)||!std::isfinite(ne))
        throw std::invalid_argument("rotated stack requires finite positive exterior indices and wavelength");
    Vec in{wide(Ex),wide(Ey)};const auto inputscale=std::max(std::abs(in[0]),std::abs(in[1]));
    if(!finite(in[0])||!finite(in[1])||!(inputscale>0))throw std::invalid_argument("rotated stack Jones input invalid");
    for(auto& x:in)x/=inputscale;
    const auto inputnorm=std::sqrt(std::norm(in[0])+std::norm(in[1]));for(auto& x:in)x/=inputnorm;
    for(const auto& l:layers){
        dielectric(l.epsilon_1);dielectric(l.epsilon_2);
        if(!std::isfinite(l.thickness_m)||l.thickness_m<0||!std::isfinite(l.axis_angle_rad)||
            std::abs(l.axis_angle_rad)>1e8)
            throw std::invalid_argument("rotated stack invalid width or axis angle");
    }
    RotatedStackResult out;
    std::array<Column,2> v{{{{W{1},W{}},{W{ne},W{}},0},{{W{},W{1}},{W{},W{ne}},0}}};
    try{
        for(auto& c:v)normalize(c);
        long double budget=1;
        const long double k=2*pi/static_cast<long double>(lambda);
        for(std::size_t j=layers.size();j>0;--j){
            const auto& l=layers[j-1];if(l.thickness_m==0)continue;
            const long double u=k*l.thickness_m,angle=std::remainder(static_cast<long double>(l.axis_angle_rad),2*pi);
            const std::array<Mode,2> m{mode(std::sqrt(wide(l.epsilon_1)),u),mode(std::sqrt(wide(l.epsilon_2)),u)};
            budget+=1+std::max(std::abs(m[0].re),std::abs(m[1].re))+std::abs(l.axis_angle_rad);
            for(auto& c:v)apply(c,m,std::cos(angle),std::sin(angle));
        }
        const long double niw=ni,new_=ne;
        const W a=v[0].e[0]+v[0].h[0]/niw,b=v[1].e[0]+v[1].h[0]/niw;
        const W c=v[0].e[1]+v[0].h[1]/niw,d=v[1].e[1]+v[1].h[1]/niw;
        const W det=a*d-b*c;const auto mag=std::abs(det);
        if(!(mag>0)||!std::isfinite(mag))return out;
        const long double cond=std::max(std::abs(a)+std::abs(b),std::abs(c)+std::abs(d))*
            std::max(std::abs(d)+std::abs(b),std::abs(c)+std::abs(a))/mag;
        const long double diagnostic=128*std::numeric_limits<long double>::epsilon()*budget*cond;
        out.entrance_condition_diagnostic=cond>std::numeric_limits<double>::max()?std::numeric_limits<double>::infinity():narrow(cond);
        out.roundoff_diagnostic=diagnostic>std::numeric_limits<double>::max()?std::numeric_limits<double>::infinity():narrow(diagnostic);
        if(!(cond<1e8L&&diagnostic<1e-7L))return out;
        const Vec z{2.L*(d*in[0]-b*in[1])/det,2.L*(-c*in[0]+a*in[1])/det};
        Vec reflected{};
        for(std::size_t i=0;i<2;++i)reflected[i]=((v[0].e[i]-v[0].h[i]/niw)*z[0]+(v[1].e[i]-v[1].h[i]/niw)*z[1])/2.L;
        const long double exterior=(std::log(new_)-std::log(niw))/2;
        out.transmission=polarized(logamp(z[0])-v[0].logscale+exterior,logamp(z[1])-v[1].logscale+exterior,std::arg(z[0]),std::arg(z[1]));
        out.reflection=polarized(logamp(reflected[0]),logamp(reflected[1]),std::arg(reflected[0]),std::arg(reflected[1]));
        out.unaccounted_power=1-out.reflection->power-out.transmission->power;
        if(out.unaccounted_power<-1e-8){out.reflection.reset();out.transmission.reset();return out;}
        out.status=RotatedStackStatus::Resolved;
    }catch(const std::overflow_error&){out.status=RotatedStackStatus::ArithmeticRange;out.reflection.reset();out.transmission.reset();}
    return out;
}
}
