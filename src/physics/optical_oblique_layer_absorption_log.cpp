#include "toxal/physics/optical_oblique_layer_absorption_log.hpp"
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
W q_of(W n,long double s){
    const W q2=(n-s)*(n+s);
    return std::sqrt(W{q2.real(),std::abs(q2.imag())});
}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W t{1},sum{1};for(int k=1;k<=12;++k){t*=z/static_cast<long double>(k+1);sum+=t;}
    return sum;
}
struct State{W e,h;long double logscale;};
State normalize(W e,W h){
    const long double a=std::max(std::abs(e),std::abs(h));
    if(!(a>0)||!std::isfinite(a))throw std::overflow_error("oblique absorption state range");
    return {e/a,h/a,std::log(a)};
}
State backward(const State& right,W eps,W q,long double u,bool te){
    const W z=2.L*I*q*u,ratio=exprel(z);
    const W C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L;
    const W over=-I*u*ratio,times=q*q*over;
    const W B=te?over:times/eps,D=te?times:eps*over;
    return normalize(C*right.e+B*right.h,D*right.e+C*right.h);
}
long double log_abs2(W v){const auto a=std::abs(v);return a==0?neginf:2*std::log(a);}
long double log_add(long double a,long double b){
    if(a==neginf)return b;
    if(b==neginf)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("oblique absorption output range");
    return static_cast<double>(x);
}
struct MomentLogs{long double plus,minus_over_q2;};
MomentLogs moments(long double x,long double y,long double u,long double abs_q){
    const long double J=x==0?1.L:-std::expm1(-2*x)/(2*x);
    const long double C=std::exp(-x)*(y==0?1.L:std::sin(y)/y);
    const long double plus=J+C;
    if(!(plus>0))throw std::domain_error("oblique absorption even moment unresolved");
    long double odd;
    if(std::max(x,std::abs(y))<1e-3L){
        const auto xx=x*x,yy=y*y;
        // (x²+y²)/|q|²=u² exactly. No division by tiny longitudinal q.
        odd=-x+2*std::log(u)+std::log(1.L/6+(xx-yy)/120+(xx*xx-xx*yy+yy*yy)/5040);
    }else{
        const long double minus=J-C;
        if(!(minus>0)||!(abs_q>0))throw std::domain_error("oblique absorption odd moment unresolved");
        odd=std::log(minus)-2*std::log(abs_q);
    }
    return {std::log(plus),odd};
}
struct LayerState{State mid;long double full_scale{},u{},x{},y{},qabs{};};
}
ObliqueLayerAbsorptionProfile oblique_incidence_layer_absorption_log(double lambda,double ni,double ne,
    double s,Polarization p,std::span<const Layer> layers){
    ObliqueLayerAbsorptionProfile out;
    // Validate same declared model, reference normal power output.
    out.response=oblique_incidence_log_stack(lambda,ni,ne,s,p,layers);
    const bool te=p==Polarization::te;
    const long double sw=s,niw=ni,new_=ne,k=2*pi/static_cast<long double>(lambda);
    const W qi=q_of(W{niw},sw),qe=q_of(W{new_},sw);
    const long double yi=te?qi.real():niw*niw/qi.real();
    auto r=normalize(te?W{1}:qe,te?qe:W{new_*new_});
    std::vector<LayerState> stored(layers.size());
    for(std::size_t j=layers.size();j>0;--j){
        const auto& l=layers[j-1];if(l.thickness_m==0)continue;
        const W n{l.index.real(),l.index.imag()},eps=n*n,q=q_of(n,sw);
        const long double u=k*l.thickness_m;
        const auto mid=backward(r,eps,q,u/2,te),left=backward(r,eps,q,u,te);
        stored[j-1]={mid,left.logscale,u,q.imag()*u,q.real()*u,std::abs(q)};
        r=left;
    }
    const auto den=std::abs(r.e+r.h/yi);
    if(!(den>0)||!std::isfinite(den))throw std::domain_error("oblique absorption entrance unresolved");
    long double log_g=std::log(2.L)-std::log(den),sum=0;
    const long double logs2=sw==0?neginf:2*std::log(sw);
    out.layers.resize(layers.size());
    for(std::size_t j=0;j<layers.size();++j){
        const auto& l=layers[j];const auto& v=stored[j];const W n{l.index.real(),l.index.imag()};
        if(l.thickness_m==0||n.real()==0||n.imag()==0)
            out.layers[j]={0,-std::numeric_limits<double>::infinity()};
        else{
            const auto m=moments(v.x,v.y,v.u,v.qabs);
            const auto e2=log_abs2(v.mid.e),h2=log_abs2(v.mid.h);
            long double weighted;
            if(te)weighted=log_add(e2+m.plus,h2+m.minus_over_q2);
            else{
                // Tangential E and longitudinal E_z = -s H/eps.
                // Parity removes cross terms in each component independently.
                const long double logeps2=4*std::log(std::abs(n));
                const auto logq4=4*std::log(v.qabs);
                const auto E_weight=log_add(m.plus,logs2+m.minus_over_q2);
                const auto H_weight=log_add(logq4+m.minus_over_q2,logs2+m.plus)-logeps2;
                weighted=log_add(e2+E_weight,h2+H_weight);
            }
            const long double logA=std::log(n.real())+std::log(n.imag())+std::log(v.u)-std::log(yi)
                +2*(log_g+v.mid.logscale-v.full_scale)+weighted;
            const long double A=std::exp(logA);
            out.layers[j]={narrow(A),narrow(logA)};sum+=A;
        }
        log_g-=v.x+v.full_scale;
    }
    const long double residual=1.L-out.response.reflectance-out.response.transmittance-sum;
    if(!std::isfinite(sum)||std::abs(residual)>1e-8L)
        throw std::runtime_error("oblique layer absorption power ledger failed");
    out.summed_absorption=narrow(sum);out.power_balance_residual=narrow(residual);
    return out;
}
}
