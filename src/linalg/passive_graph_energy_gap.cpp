#include "toxal/linalg/passive_graph_energy_gap.hpp"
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
struct I{double lo{},hi{};};
bool ieee(){
#if defined(__FAST_MATH__)
    return false;
#else
    if(!std::numeric_limits<double>::is_iec559||std::numeric_limits<double>::radix!=2||
       std::numeric_limits<double>::digits!=53||FLT_EVAL_METHOD!=0||
       std::numeric_limits<double>::has_denorm!=std::denorm_present||std::fegetround()!=FE_TONEAREST)return false;
    volatile double t=std::numeric_limits<double>::denorm_min(),n=std::numeric_limits<double>::min(),h=.5;
    volatile double twice=t+t,sub=n*h;
    return t>0&&twice>t&&sub>0&&sub<n&&std::nextafter(0.,1.)==t;
#endif
}
bool round(double x,bool hi,double& y){
    if(!std::isfinite(x))return false;
    y=std::nextafter(x,hi?inf:-inf);return std::isfinite(y);
}
bool add(double a,double b,bool hi,double& z){
    if(a==0){z=b;return std::isfinite(z);}
    if(b==0){z=a;return std::isfinite(z);}
    if(a==-b){z=0;return true;}
    return round(a+b,hi,z);
}
bool mul(double a,double b,bool hi,double& z){
    if(a==0||b==0){z=0;return true;}
    if(a==1){z=b;return std::isfinite(z);}
    if(b==1){z=a;return std::isfinite(z);}
    return round(a*b,hi,z);
}
bool div(double a,double b,bool hi,double& z){
    if(!(b>0))return false;
    if(a==0){z=0;return true;}
    if(b==1){z=a;return std::isfinite(a);}
    if(a==b||a==-b){z=a>0?1.:-1.;return true;}
    return round(a/b,hi,z);
}
I point(double x){return {x,x};}
I neg(I x){return {-x.hi,-x.lo};}
I hull(I a,I b){return {std::min(a.lo,b.lo),std::max(a.hi,b.hi)};}
I hinge(I a){return {std::max(0.,a.lo),std::max(0.,a.hi)};}
bool plus(I a,I b,I& z){return add(a.lo,b.lo,false,z.lo)&&add(a.hi,b.hi,true,z.hi);}
bool subtract(I a,I b,I& z){return plus(a,neg(b),z);}
bool times(I a,double b,I& z){return mul(a.lo,b,false,z.lo)&&mul(a.hi,b,true,z.hi);}
bool divide(I a,I b,I& z){
    if(!(b.lo>0))return false;
    const double lower_d=a.lo>=0?b.hi:b.lo,upper_d=a.hi>=0?b.lo:b.hi;
    return div(a.lo,lower_d,false,z.lo)&&div(a.hi,upper_d,true,z.hi);
}
double absmax(I x){return std::max(std::abs(x.lo),std::abs(x.hi));}
bool nonnegative(double x){return std::isfinite(x)&&x>=0;}
bool upsum(double a,double b,double& out){return add(a,b,true,out);}
bool scaled(double m,int e,double& out){
    if(m==0){out=0;return true;}
    return round(std::ldexp(m,e),true,out);
}
// Positive product with powers-of-two exponent separation; prevents avoidable
// overflow of squared residuals before their final division or multiplication.
bool edge_square(double r,double g,double& z){
    if(r==0){z=0;return true;}
    int er,eg;double mr=std::frexp(r,&er),mg=std::frexp(g,&eg),a,b;
    return mul(mr,mr,true,a)&&div(a,mg,true,b)&&scaled(b,2*er-eg-1,z);
}
bool weighted_square(double r,double w,double& z){
    if(r==0||w==0){z=0;return true;}
    int er,ew;double mr=std::frexp(r,&er),mw=std::frexp(w,&ew),a,b;
    return mul(mr,mr,true,a)&&mul(a,mw,true,b)&&scaled(b,2*er+ew-1,z);
}
bool triple(double a,double b,double c,double& z){
    if(a==0||b==0||c==0){z=0;return true;}
    int ea,eb,ec;
    double ma=std::frexp(a,&ea),mb=std::frexp(b,&eb),mc=std::frexp(c,&ec),x,y;
    return mul(ma,mb,true,x)&&mul(x,mc,true,y)&&scaled(y,ea+eb+ec,z);
}
void validate(std::span<const ThresholdSink> s,std::span<const PassiveGraphLink> e,
              std::span<const double> q,std::span<const double> x){
    if(s.empty()||q.size()!=s.size()||x.size()!=s.size())throw std::invalid_argument("graph energy gap shape");
    for(std::size_t i=0;i<s.size();++i)
        if(!nonnegative(s[i].baseline)||!nonnegative(s[i].activated)||!std::isfinite(s[i].threshold)||
           !std::isfinite(q[i])||!std::isfinite(x[i]))throw std::invalid_argument("graph energy gap passive coefficients");
    for(const auto& p:e)
        if(p.a>=s.size()||p.b>=s.size()||p.a==p.b||!nonnegative(p.conductance))
            throw std::invalid_argument("graph energy gap edge");
}
}
GraphEnergyGapResult certify_passive_graph_energy_gap(
    std::span<const ThresholdSink> s,std::span<const PassiveGraphLink> e,
    std::span<const double> q,std::span<const double> x,std::span<const double> flux,
    const GraphEnergyGapOptions& o){
    validate(s,e,q,x);
    if(flux.size()!=e.size())throw std::invalid_argument("graph energy gap flux shape");
    for(double p:flux)if(!std::isfinite(p))throw std::invalid_argument("graph energy gap finite flux");
    GraphEnergyGapResult fail;
    if(!ieee()){fail.status=GraphEnergyGapStatus::ArithmeticUnsupported;return fail;}
    if(s.size()>o.maximum_nodes||e.size()>o.maximum_edges){fail.status=GraphEnergyGapStatus::WorkBudget;return fail;}
    GraphEnergyGapResult r;
    const std::size_t n=s.size();std::vector<I> y; y.reserve(n);
    for(double a:q)y.push_back(point(a));
    r.edge_gap_upper.reserve(e.size());r.node_gap_upper.reserve(n);
    double total=0;
    for(std::size_t k=0;k<e.size();++k){
        const auto& a=e[k];const double p=flux[k],g=a.conductance;
        if(g==0&&p!=0){fail.status=GraphEnergyGapStatus::DualDomainUnavailable;return fail;}
        if(!subtract(y[a.a],point(p),y[a.a])||!plus(y[a.b],point(p),y[a.b]))return fail;
        double gap=0;
        if(g>0){
            I delta,force,residual;
            if(!subtract(point(x[a.a]),point(x[a.b]),delta)||!times(delta,g,force)||
               !subtract(force,point(p),residual)||!edge_square(absmax(residual),g,gap))return fail;
        }
        r.edge_gap_upper.push_back(gap);if(!upsum(total,gap,total))return fail;
    }
    for(std::size_t i=0;i<n;++i){
        const auto& a=s[i];const double base=a.baseline,h=a.activated,t=a.threshold;
        I minimizer{};
        if(base==0&&h==0){
            if(y[i].lo!=0||y[i].hi!=0){fail.status=GraphEnergyGapStatus::DualDomainUnavailable;return fail;}
            minimizer=point(x[i]);
        }else if(base==0){
            if(y[i].lo<0){fail.status=GraphEnergyGapStatus::DualDomainUnavailable;return fail;}
            I z;
            if(!divide(y[i],point(h),z)||!plus(point(t),z,minimizer))return fail;
        }else if(h==0){
            if(!divide(y[i],point(base),minimizer))return fail;
        }else{
            I threshold_gradient;
            if(!times(point(t),base,threshold_gradient))return fail;
            const bool inactive=y[i].lo<=threshold_gradient.hi,active=y[i].hi>=threshold_gradient.lo;
            if(inactive){
                if(!divide(y[i],point(base),minimizer))return fail;
            }
            if(active){
                I d,den,z,a_min;
                if(!subtract(y[i],threshold_gradient,d)||!plus(point(base),point(h),den)||
                   !divide(d,den,z)||!plus(point(t),z,a_min))return fail;
                minimizer=inactive?hull(minimizer,a_min):a_min;
            }
        }
        double base_gap=0,hinge_gap=0,cross_gap=0;
        if(base>0){
            I dx;if(!subtract(point(x[i]),minimizer,dx)||!weighted_square(absmax(dx),base,base_gap))return fail;
        }
        if(h>0){
            I hx,hm,nh,d;
            if(!subtract(point(x[i]),point(t),hx)||!subtract(minimizer,point(t),hm)||
               !subtract(point(t),point(x[i]),nh)||!subtract(hinge(hx),hinge(hm),d)||
               !weighted_square(absmax(d),h,hinge_gap)||!triple(h,hinge(hm).hi,hinge(nh).hi,cross_gap))return fail;
        }
        double gap;
        if(!upsum(base_gap,hinge_gap,gap)||!upsum(gap,cross_gap,gap)||!upsum(total,gap,total))return fail;
        r.node_gap_upper.push_back(gap);r.dual_sink_lower.push_back(y[i].lo);r.dual_sink_upper.push_back(y[i].hi);
    }
    r.status=GraphEnergyGapStatus::Certified;r.gap_upper=total;r.edge_flux.assign(flux.begin(),flux.end());return r;
}
GraphEnergyGapResult propose_passive_graph_energy_gap(
    std::span<const ThresholdSink> s,std::span<const PassiveGraphLink> e,
    std::span<const double> q,std::span<const double> x,const GraphEnergyGapOptions& o){
    validate(s,e,q,x);
    GraphEnergyGapResult bad;
    if(!ieee()){bad.status=GraphEnergyGapStatus::ArithmeticUnsupported;return bad;}
    if(s.size()>o.maximum_nodes||e.size()>o.maximum_edges){bad.status=GraphEnergyGapStatus::WorkBudget;return bad;}
    std::vector<double> p;p.reserve(e.size());
    for(const auto& a:e){
        const double v=a.conductance==0?0.:a.conductance*(x[a.a]-x[a.b]);
        if(!std::isfinite(v))return bad;
        p.push_back(v);
    }
    return certify_passive_graph_energy_gap(s,e,q,x,p,o);
}
}
