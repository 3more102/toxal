#include "toxal/linalg/passive_graph_source_response.hpp"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
namespace {
constexpr double inf=std::numeric_limits<double>::infinity();
bool ieee(){
#if defined(__FAST_MATH__)
    return false;
#else
    if(!std::numeric_limits<double>::is_iec559||std::numeric_limits<double>::radix!=2||
       std::numeric_limits<double>::digits!=53||FLT_EVAL_METHOD!=0||
       std::numeric_limits<double>::has_denorm!=std::denorm_present||std::fegetround()!=FE_TONEAREST)return false;
    volatile double tiny=std::numeric_limits<double>::denorm_min(),normal=std::numeric_limits<double>::min(),half=.5;
    volatile double twice=tiny+tiny,sub=normal*half;
    return tiny>0&&twice>tiny&&sub>0&&sub<normal&&std::nextafter(0.,1.)==tiny;
#endif
}
bool rnd(double x,bool hi,double& y){
    if(!std::isfinite(x))return false;
    y=std::nextafter(x,hi?inf:-inf);return std::isfinite(y);
}
bool add(double a,double b,bool hi,double& z){
    if(a==0){z=b;return std::isfinite(z);}
    if(b==0){z=a;return std::isfinite(z);}
    if(a==-b){z=0;return true;}
    return rnd(a+b,hi,z);
}
bool sub(double a,double b,bool hi,double& z){return add(a,-b,hi,z);}
bool mul(double a,double b,bool hi,double& z){
    if(a==0||b==0){z=0;return true;}
    if(a==1){z=b;return std::isfinite(z);}
    if(b==1){z=a;return std::isfinite(z);}
    return rnd(a*b,hi,z);
}
bool div(double a,double b,bool hi,double& z){
    if(!(b>0))return false;
    if(a==0){z=0;return true;}
    if(b==1){z=a;return std::isfinite(z);}
    return rnd(a/b,hi,z);
}
bool usable(const NonlinearGraphResult& r){
    return r.status==NonlinearGraphStatus::Certified||r.status==NonlinearGraphStatus::WideCertified;
}
bool zero(const std::vector<double>& v){return std::all_of(v.begin(),v.end(),[](double a){return a==0;});}
// For cold<t<hot, secant fraction (hot-t)/(hot-cold) is monotone
// nondecreasing in both cold/hot. Bound at supplied binary64 corner values.
bool crossing_ratio(double cold,double hot,double threshold,bool hi,double& value){
    double numerator,denominator;
    if(!sub(hot,threshold,hi,numerator)||!sub(hot,cold,!hi,denominator)||!(denominator>0))return false;
    return div(std::max(0.,numerator),denominator,hi,value);
}
}
GraphSourceResponseResult enclose_nonlinear_graph_source_response(
    std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
    std::span<const double> q0,std::span<const double> q1,const GraphSourceResponseOptions& o){
    const auto n=sinks.size();
    if(!n||q0.size()!=n||q1.size()!=n)throw std::invalid_argument("source response shape");
    for(std::size_t i=0;i<n;++i){
        if(!std::isfinite(q0[i])||!std::isfinite(q1[i])||
           !std::isfinite(sinks[i].baseline)||sinks[i].baseline<0||
           !std::isfinite(sinks[i].activated)||sinks[i].activated<0||!std::isfinite(sinks[i].threshold))
            throw std::invalid_argument("source response passive finite inputs");
    }
    GraphSourceResponseResult result;
    if(!ieee()){result.status=GraphSourceResponseStatus::ArithmeticUnsupported;return result;}
    const auto before=solve_nonlinear_passive_graph(sinks,links,q0,o.endpoint_options);++result.endpoint_solves;
    if(!usable(before))return result;
    const bool same=std::equal(q0.begin(),q0.end(),q1.begin());
    if(same){
        result.status=GraphSourceResponseStatus::CertifiedDirectOnly;
        result.lower=result.upper=result.direct_lower=result.direct_upper=std::vector<double>(n,0);
        return result;
    }
    const auto after=solve_nonlinear_passive_graph(sinks,links,q1,o.endpoint_options);++result.endpoint_solves;
    if(!usable(after))return result;
    std::vector<double> dl(n),du(n);
    for(std::size_t i=0;i<n;++i)
        if(!sub(after.lower[i],before.upper[i],false,dl[i])||
           !sub(after.upper[i],before.lower[i],true,du[i])||dl[i]>du[i]){
            result.status=GraphSourceResponseStatus::ArithmeticRange;return result;
        }
    result.status=GraphSourceResponseStatus::CertifiedDirectOnly;
    result.lower=result.direct_lower=dl;result.upper=result.direct_upper=du;
    if(o.maximum_comparison_solves==0)return result;
    std::vector<double> delta_lo(n),delta_hi(n),pos_lo(n),pos_hi(n),neg_lo(n),neg_hi(n),diag_lo(n),diag_hi(n);
    std::vector<ThresholdSink> low(n),high(n);
    for(std::size_t i=0;i<n;++i){
        if(!sub(q1[i],q0[i],false,delta_lo[i])||!sub(q1[i],q0[i],true,delta_hi[i]))return result;
        pos_lo[i]=std::max(0.,delta_lo[i]);pos_hi[i]=std::max(0.,delta_hi[i]);
        neg_lo[i]=std::max(0.,-delta_hi[i]);neg_hi[i]=std::max(0.,-delta_lo[i]);
        const auto& s=sinks[i];double a=0,b=1;
        if(s.activated==0||(before.upper[i]<=s.threshold&&after.upper[i]<=s.threshold)){
            b=0;++result.inactive;
        }else if(before.lower[i]>=s.threshold&&after.lower[i]>=s.threshold){
            a=1;++result.active;
        }else{
            const bool forward=before.upper[i]<s.threshold&&after.lower[i]>s.threshold;
            const bool reverse=after.upper[i]<s.threshold&&before.lower[i]>s.threshold;
            if(forward||reverse){
                const auto& cold=forward?before:after;const auto& hot=forward?after:before;
                double l,u;
                if(crossing_ratio(cold.lower[i],hot.lower[i],s.threshold,false,l)&&
                   crossing_ratio(cold.upper[i],hot.upper[i],s.threshold,true,u)&&l<=u){
                    a=std::clamp(l,0.,1.);b=std::clamp(u,0.,1.);++result.crossing;
                }else ++result.ambiguous;
            }else ++result.ambiguous;
        }
        double part_lo,part_hi;
        if(!mul(a,s.activated,false,part_lo)||!mul(b,s.activated,true,part_hi)||
           !add(s.baseline,std::max(0.,part_lo),false,diag_lo[i])||
           !add(s.baseline,std::max(0.,part_hi),true,diag_hi[i]))return result;
        // Known baseline s is itself a valid lower bound on secant sink.
        diag_lo[i]=std::max(s.baseline,diag_lo[i]);
        if(diag_hi[i]<diag_lo[i])return result;
        low[i]={diag_lo[i],0,0};high[i]={diag_hi[i],0,0};
    }
    // Inverse-positive matrices and nonnegative right-hand sides:
    // A_high^-1 q_low <= actual response <= A_low^-1 q_high.
    auto bound=[&](const std::vector<ThresholdSink>& ss,const std::vector<double>& q,bool upper,std::vector<double>& z){
        if(zero(q)){z.assign(n,0);return true;}
        if(result.comparison_solves>=o.maximum_comparison_solves)return false;
        ++result.comparison_solves;
        const auto p=solve_nonlinear_passive_graph(ss,links,q,o.comparison_options);
        if(!usable(p))return false;
        z=upper?p.upper:p.lower;
        for(double& v:z)v=std::max(0.,v);
        return true;
    };
    std::vector<double> pl,pu,nl,nu;
    if(!bound(high,pos_lo,false,pl)||!bound(low,pos_hi,true,pu)||
       !bound(high,neg_lo,false,nl)||!bound(low,neg_hi,true,nu))return result;
    std::vector<double> lower(n),upper(n);
    for(std::size_t i=0;i<n;++i){
        double l,h;
        if(!sub(pl[i],nu[i],false,l)||!sub(pu[i],nl[i],true,h))return result;
        lower[i]=std::max(dl[i],l);upper[i]=std::min(du[i],h);
        if(lower[i]>upper[i])return result; // withhold optional comparison, keep direct
    }
    result.status=GraphSourceResponseStatus::CertifiedComparison;
    result.lower=std::move(lower);result.upper=std::move(upper);
    result.secant_sink_lower=std::move(diag_lo);result.secant_sink_upper=std::move(diag_hi);
    return result;
}
}
