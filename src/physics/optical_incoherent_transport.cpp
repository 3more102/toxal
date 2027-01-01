#include "toxal/physics/optical_incoherent_transport.hpp"
#include "toxal/physics/optical_layer_absorption_log.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;
constexpr W N=-std::numeric_limits<W>::infinity();
W add(W a,W b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
W log1m(W x){
    if(x==N)return 0;
    if(x==0)return N;
    if(!(x<0))throw std::runtime_error("incoherent complement outside unit interval");
    return x<-std::log(2.L)?std::log1p(-std::exp(x)):std::log(-std::expm1(x));
}
void positive(double x){if(!(x>0)||!std::isfinite(x))throw std::invalid_argument("incoherent ports and wavelength must be finite positive");}
struct Dir{W r,t,a;W q()const{return add(t,a);}};
struct Pair{Dir l,r;};
W ledger(const Dir&d){return std::abs(add(d.r,d.q()));}
void validate(const Pair&p){
    if(!std::isfinite(p.l.t)||!std::isfinite(p.r.t)||ledger(p.l)>1e-8L||ledger(p.r)>1e-8L)
        throw std::runtime_error("incoherent intensity energy ledger failed");
    for(auto d:{p.l,p.r})for(W v:{d.r,d.t,d.a})
        if(std::isnan(v)||v>1e-8L)throw std::runtime_error("incoherent intensity probability outside range");
}
Pair interface(double a,double b){
    const W low=std::min(a,b),high=std::max(a,b),v=low/high;
    W t,r;
    if(a==b){t=0;r=N;}
    else if(v<.25L){
        t=std::log(4.L)+std::log(v)-2*std::log1p(v);
        r=log1m(t);
    }else{
        const W delta=high-low;
        r=2*(std::log(delta)-std::log(high+low));
        t=log1m(r);
    }
    return {{r,t,N},{r,t,N}};
}
Dir coherent_dir(double lambda,double ni,double ne,std::span<const Layer> layers){
    const auto p=normal_incidence_layer_absorption_log(lambda,ni,ne,layers);
    W a=N;
    for(const auto& l:p.layers)a=add(a,l.log_absorbed_fraction);
    const auto r=std::abs(std::complex<W>{p.response.reflection.real(),p.response.reflection.imag()});
    return {r==0?N:2*std::log(r),p.response.log_transmittance,a};
}
Pair coherent(double lambda,const CoherentIntensitySection&s){
    positive(s.left_index);positive(s.right_index);
    if(s.layers.empty())return interface(s.left_index,s.right_index);
    std::vector<Layer> rev(s.layers.rbegin(),s.layers.rend());
    return {coherent_dir(lambda,s.left_index,s.right_index,s.layers),coherent_dir(lambda,s.right_index,s.left_index,rev)};
}
Pair bulk(const IncoherentBulkSection&s){
    positive(s.index);
    if(!(s.optical_depth>=0)||!std::isfinite(s.optical_depth))
        throw std::invalid_argument("incoherent optical depth must be finite nonnegative");
    const W t=-static_cast<W>(s.optical_depth);
    return {{N,t,log1m(t)},{N,t,log1m(t)}};
}
Pair append(const Pair&A,const Pair&B){
    // D=1-R_AR R_BL = Q_AR+R_AR Q_BL, Q=T+A.
    // Log-complement path remains finite even when both linear R round 1.
    const W den=add(A.r.q(),A.r.r+B.l.q());
    if(!std::isfinite(den))throw std::runtime_error("incoherent cavity denominator unresolved");
    Pair p;
    p.l.t=A.l.t+B.l.t-den;
    p.r.t=B.r.t+A.r.t-den;
    p.l.r=add(A.l.r,A.l.t+A.r.t+B.l.r-den);
    p.r.r=add(B.r.r,B.r.t+B.l.t+A.r.r-den);
    p.l.a=add(A.l.a,A.l.t+add(B.l.a,B.l.r+A.r.a)-den);
    p.r.a=add(B.r.a,B.r.t+add(A.r.a,A.r.r+B.l.a)-den);
    validate(p);return p;
}
double narrow(W x){
    if(x==N)return -std::numeric_limits<double>::infinity();
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("incoherent transport log result range");
    return static_cast<double>(x);
}
IntensityDirection result(const Dir&d){
    return {narrow(std::exp(d.r)),narrow(std::exp(d.t)),narrow(std::exp(d.a)),
        narrow(d.r),narrow(d.t),narrow(d.a)};
}
}
IncoherentTransportResult solve_incoherent_optical_transport(double wavelength,std::span<const IncoherentSection> sections){
    positive(wavelength);if(sections.empty())throw std::invalid_argument("incoherent transport requires at least one section");
    Pair p{};double port=0;bool first=true;W maximum=0;
    for(const auto& section:sections){
        Pair q;double left,right;
        if(const auto*c=std::get_if<CoherentIntensitySection>(&section)){
            left=c->left_index;right=c->right_index;q=coherent(wavelength,*c);
        }else{
            const auto& b=std::get<IncoherentBulkSection>(section);left=right=b.index;q=bulk(b);
        }
        if(!first&&port!=left)throw std::invalid_argument("incoherent neighboring real-index ports must match exactly");
        validate(q);
        p=first?q:append(p,q);
        first=false;port=right;
        maximum=std::max({maximum,ledger(q.l),ledger(q.r),ledger(p.l),ledger(p.r)});
    }
    return {result(p.l),result(p.r),narrow(maximum),narrow(std::abs(p.l.t-p.r.t))};
}
}
