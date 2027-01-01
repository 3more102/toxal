#include "toxal/physics/optical_diffuse_angular_transport.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace toxal::optics {
namespace {
using W=long double;
constexpr W N=-std::numeric_limits<W>::infinity(),pi=std::numbers::pi_v<W>;
using Logs=std::array<W,3>;
constexpr std::array<W,4> x8{.1834346424956498049394761L,.5255324099163289858177390L,.7966664774136267395915539L,.9602898564975362316835609L};
constexpr std::array<W,4> w8{.3626837833783619829651504L,.3137066458778872873379622L,.2223810344533744705443560L,.1012285362903762591525314L};
constexpr std::array<W,8> x16{.0950125098376374401853193L,.2816035507792589132304609L,.4580167776572273863424194L,.6178762444026437484466718L,.7554044083550030338951012L,.8656312023878317438804679L,.9445750230732325760779884L,.9894009349916499325961542L};
constexpr std::array<W,8> w16{.1894506104550684962853967L,.1826034150449235888667637L,.1691565193950025381893121L,.1495959888165767320815017L,.1246289712555338720524763L,.0951585116824927848099251L,.0622535239386478928628438L,.0271524594117540948517806L};
W add(W a,W b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
W difference(W a,W b){
    if(a==b)return N;
    if(a==N)return b;
    if(b==N)return a;
    const W high=std::max(a,b),low=std::min(a,b);
    return high+std::log(-std::expm1(low-high));
}
double narrow(W x){
    if(x==N)return -std::numeric_limits<double>::infinity();
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("diffuse angular output range");
    return static_cast<double>(x);
}
struct Panel{W a,b,lo,hi;unsigned depth;Logs value,error;};
struct Context {
    double lambda,ni,ne;Polarization pol;std::span<const Layer> layers;
    std::size_t evaluations{},rounded{};
    Logs node(W a,W b,W t){
        const W sine=std::sin(pi*t/2);
        const W x=a+(b-a)*sine*sine;
        double s=static_cast<double>(static_cast<W>(ni)*std::sqrt(x));
        if(s>=ni){s=std::nextafter(ni,0.);++rounded;}
        ++evaluations;
        const W jac=(b-a)*pi/2*std::sin(pi*t);
        if(!(jac>0))throw std::domain_error("diffuse angular endpoint Jacobian unresolved");
        const W lj=std::log(jac);
        if(layers.empty()&&ni==ne)return {N,lj,N};
        const auto r=oblique_incidence_layer_absorption_log(lambda,ni,ne,s,pol,layers);
        W A=N;for(const auto& l:r.layers)A=add(A,l.log_absorbed_fraction);
        const W R=r.response.reflectance;
        return {R==0?N:std::log(R)+lj,static_cast<W>(r.response.log_transmittance)+lj,A+lj};
    }
    template<std::size_t K>
    Logs rule(W a,W b,W lo,W hi,const std::array<W,K>&xs,const std::array<W,K>&ws){
        Logs out{N,N,N};const W mid=(lo+hi)/2,half=(hi-lo)/2;
        for(std::size_t i=0;i<K;++i)for(int sign:{-1,1}){
            const auto v=node(a,b,mid+sign*half*xs[i]);
            const W lw=std::log(half*ws[i]);
            for(std::size_t j=0;j<3;++j)out[j]=add(out[j],v[j]+lw);
        }
        return out;
    }
    Panel panel(W a,W b,W lo,W hi,unsigned depth){
        const auto coarse=rule(a,b,lo,hi,x8,w8),fine=rule(a,b,lo,hi,x16,w16);
        Logs err{};for(std::size_t j=0;j<3;++j)err[j]=difference(coarse[j],fine[j]);
        return {a,b,lo,hi,depth,fine,err};
    }
};
}
DiffuseAngularResult integrate_diffuse_optical_angular_transport(double lambda,double ni,double ne,
    Polarization pol,std::span<const Layer> layers,const DiffuseAngularOptions&o){
    if(!(lambda>0)||!std::isfinite(lambda)||!(ni>0)||!std::isfinite(ni)||!(ne>0)||!std::isfinite(ne)||
       !(o.relative_tolerance>0&&o.relative_tolerance<.1)||!std::isfinite(o.relative_tolerance)||
       o.maximum_depth>30||(pol!=Polarization::te&&pol!=Polarization::tm))
        throw std::invalid_argument("diffuse angular requires valid passive optical incidence and refinement limits");
    const W ratio=static_cast<W>(ne)/ni,critical=ratio*ratio;
    const bool split=critical>0&&critical<1;
    if(o.maximum_evaluations<(split?48U:24U))
        throw std::invalid_argument("diffuse angular node budget too small for initial panels");
    Context c{lambda,ni,ne,pol,layers};
    std::vector<Panel> panels;
    if(split){panels.push_back(c.panel(0,critical,0,1,0));panels.push_back(c.panel(critical,1,0,1,0));}
    else panels.push_back(c.panel(0,1,0,1,0));
    const W logtol=std::log(static_cast<W>(o.relative_tolerance));
    Logs total{},err{};DiffuseAngularStatus status=DiffuseAngularStatus::BudgetLimit;W worst=N;
    while(true){
        total.fill(N);err.fill(N);
        for(const auto&p:panels)for(std::size_t j=0;j<3;++j){total[j]=add(total[j],p.value[j]);err[j]=add(err[j],p.error[j]);}
        worst=N;for(std::size_t j=0;j<3;++j)if(err[j]!=N)worst=std::max(worst,err[j]-total[j]);
        if(worst<=logtol){status=DiffuseAngularStatus::ConvergenceEstimate;break;}
        if(o.maximum_evaluations-c.evaluations<48)break;
        std::size_t best=panels.size();W score=N;
        for(std::size_t i=0;i<panels.size();++i){
            if(panels[i].depth>=o.maximum_depth)continue;
            W local=N;
            for(std::size_t j=0;j<3;++j)
                if(panels[i].error[j]!=N)local=std::max(local,panels[i].error[j]-total[j]);
            if(local>score){score=local;best=i;}
        }
        if(best==panels.size())break;
        const auto p=panels[best];const W mid=(p.lo+p.hi)/2;
        auto lower=c.panel(p.a,p.b,p.lo,mid,p.depth+1),upper=c.panel(p.a,p.b,mid,p.hi,p.depth+1);
        panels[best]=lower;panels.push_back(upper);
    }
    const auto ledger=std::abs(add(add(total[0],total[1]),total[2]));
    if(ledger>1e-8L)throw std::runtime_error("diffuse angular integrated power ledger failed");
    return {narrow(std::exp(total[0])),narrow(std::exp(total[1])),narrow(std::exp(total[2])),
        narrow(total[0]),narrow(total[1]),narrow(total[2]),narrow(std::exp(worst)),narrow(ledger),
        c.evaluations,panels.size(),c.rounded,status};
}
}
