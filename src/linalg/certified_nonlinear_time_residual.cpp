#include "toxal/linalg/certified_nonlinear_time_residual.hpp"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
namespace {
constexpr double infinity=std::numeric_limits<double>::infinity();
struct I{double lo{},hi{};};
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
bool rounded(double x,bool upper,double& out){
    if(!std::isfinite(x))return false;
    out=std::nextafter(x,upper?infinity:-infinity);
    return std::isfinite(out);
}
bool add(double a,double b,bool upper,double& out){
    if(a==0){out=b;return std::isfinite(b);}
    if(b==0){out=a;return std::isfinite(a);}
    if(a==-b){out=0;return true;}
    return rounded(a+b,upper,out);
}
bool mul(double a,double b,bool upper,double& out){
    if(a==0||b==0){out=0;return true;}
    if(a==1){out=b;return std::isfinite(b);}
    if(b==1){out=a;return std::isfinite(a);}
    return rounded(a*b,upper,out);
}
bool divp(double a,double b,bool upper,double& out){
    if(a==0){out=0;return true;}
    if(b==1){out=a;return std::isfinite(a);}
    return rounded(a/b,upper,out);
}
I point(double a){return {a,a};}
I minus(I a){return {-a.hi,-a.lo};}
bool plus(I a,I b,I& z){return add(a.lo,b.lo,false,z.lo)&&add(a.hi,b.hi,true,z.hi);}
bool subtract(I a,I b,I& z){return plus(a,minus(b),z);}
bool positive_mul(I a,double b,I& z){return mul(a.lo,b,false,z.lo)&&mul(a.hi,b,true,z.hi);}
bool positive_div(I a,double b,I& z){return divp(a.lo,b,false,z.lo)&&divp(a.hi,b,true,z.hi);}
bool midpoint(I a,I b,I& z){
    if(a.lo==b.lo&&a.hi==b.hi){z=a;return true;}
    if(a.lo==a.hi&&b.lo==b.hi&&a.lo==-b.lo){z={0,0};return true;}
    I h,j;return positive_mul(a,.5,h)&&positive_mul(b,.5,j)&&plus(h,j,z);
}
I hull(I a,I b){return {std::min(a.lo,b.lo),std::max(a.hi,b.hi)};}
I hinge(I a){return {std::max(0.,a.lo),std::max(0.,a.hi)};}
double abs_upper(I a){return std::max(std::abs(a.lo),std::abs(a.hi));}
bool nonnegative(double x){return std::isfinite(x)&&x>=0;}
bool positive(double x){return std::isfinite(x)&&x>0;}
bool upper_product(double a,double b,double& out){
    if(!mul(a,b,true,out))return false;
    out=std::max(0.,out);return true;
}
bool upper_sum(double a,double b,double& out){
    if(!add(a,b,true,out))return false;
    out=std::max(0.,out);return true;
}
struct Leaf{std::vector<I> a,b;std::size_t depth{};};
bool proven_affine(const Leaf& l,const NonlinearTimeStep& step){
    for(std::size_t i=0;i<l.a.size();++i){
        const auto& s=step.sinks[i];
        if(s.activated==0)continue;
        const auto u=hull(l.a[i],l.b[i]);
        if(u.lo<s.threshold&&u.hi>s.threshold)return false;
    }
    return true;
}
}
CertifiedTimeResidualAudit certify_nonlinear_graph_time_residual(
    std::span<const double> c,std::span<const NonlinearTimeStep> steps,
    std::span<const double> endpoints,double initial_error,const CertifiedTimeResidualOptions& o){
    const auto n=c.size();
    if(!n||!nonnegative(initial_error)||steps.size()==std::numeric_limits<std::size_t>::max()||
       steps.size()+1>std::numeric_limits<std::size_t>::max()/n||endpoints.size()!=(steps.size()+1)*n||
       o.maximum_outer_depth>52||o.affine_options.maximum_depth>52||
       !nonnegative(o.affine_options.absolute_tolerance)||!nonnegative(o.affine_options.relative_tolerance))
        throw std::invalid_argument("certified time audit shape/options");
    for(double x:c)if(!positive(x))throw std::invalid_argument("certified time audit capacity");
    for(double x:endpoints)if(!std::isfinite(x))throw std::invalid_argument("certified time audit endpoint");
    for(const auto& s:steps){
        if(!positive(s.duration)||s.source.size()!=n||s.sinks.size()!=n)throw std::invalid_argument("certified time audit step");
        for(std::size_t i=0;i<n;++i){
            const auto& p=s.sinks[i];
            if(!std::isfinite(s.source[i])||!nonnegative(p.baseline)||!nonnegative(p.activated)||!std::isfinite(p.threshold))
                throw std::invalid_argument("certified time audit passive row");
        }
        for(const auto& e:s.links)if(e.a>=n||e.b>=n||e.a==e.b||!nonnegative(e.conductance))
            throw std::invalid_argument("certified time audit edge");
    }
    CertifiedTimeResidualAudit bad;
    if(!ieee()){bad.status=CertifiedTimeStatus::ArithmeticUnsupported;return bad;}
    if(n>o.maximum_nodes||steps.size()>o.maximum_steps||o.maximum_outer_leaves==0||
       n>std::numeric_limits<std::size_t>::max()/2){bad.status=CertifiedTimeStatus::WorkBudget;return bad;}
    for(const auto& s:steps)if(s.links.size()>o.maximum_edges_per_step||
       s.links.size()>std::numeric_limits<std::size_t>::max()-n){
        bad.status=CertifiedTimeStatus::WorkBudget;return bad;}
    std::vector<CertifiedTimeResidualStep> result;result.reserve(steps.size());
    std::size_t rows=0;double accumulated=initial_error;bool limited=false;
    std::vector<I> derivative(n),r0(n),r1(n),states(n);
    std::vector<Binary64AffineLine> lines;lines.reserve(2*n);
    for(std::size_t k=0;k<steps.size();++k){
        const auto& s=steps[k];const auto a=endpoints.subspan(k*n,n),b=endpoints.subspan((k+1)*n,n);
        Leaf initial;initial.a.reserve(n);initial.b.reserve(n);
        for(std::size_t i=0;i<n;++i){
            initial.a.push_back(point(a[i]));initial.b.push_back(point(b[i]));
            I diff;
            if(!subtract(point(b[i]),point(a[i]),diff)||!positive_div(diff,s.duration,derivative[i]))return bad;
        }
        std::vector<Leaf> pending;pending.push_back(std::move(initial));
        std::size_t leaves=1;CertifiedTimeResidualStep ledger{};
        auto evaluate=[&](const std::vector<I>& u,std::vector<I>& rate)->bool{
            const auto work=n+s.links.size(); // one row and one edge traversal
            if(work>o.maximum_total_rate_rows-rows){bad.status=CertifiedTimeStatus::WorkBudget;return false;}
            rows+=work;
            for(std::size_t i=0;i<n;++i){
                const auto& p=s.sinks[i];I base,delta,active,combined;
                if(!positive_mul(u[i],p.baseline,base))return false;
                if(p.activated!=0&&(!subtract(u[i],point(p.threshold),delta)||
                   !positive_mul(hinge(delta),p.activated,active)))return false;
                if(!plus(base,active,combined)||!subtract(combined,point(s.source[i]),rate[i]))return false;
            }
            for(const auto& e:s.links){
                if(e.conductance==0)continue;
                I d,flux;
                if(!subtract(u[e.a],u[e.b],d)||!positive_mul(d,e.conductance,flux)||
                   !plus(rate[e.a],flux,rate[e.a])||!subtract(rate[e.b],flux,rate[e.b]))return false;
            }
            for(std::size_t i=0;i<n;++i)
                if(!positive_div(rate[i],c[i],rate[i])||!plus(rate[i],derivative[i],rate[i]))return false;
            return true;
        };
        while(!pending.empty()){
            Leaf leaf=std::move(pending.back());pending.pop_back();
            const bool affine=proven_affine(leaf,s);
            if(!affine&&leaves<o.maximum_outer_leaves&&leaf.depth<o.maximum_outer_depth){
                std::vector<I> mid(n);
                for(std::size_t i=0;i<n;++i)if(!midpoint(leaf.a[i],leaf.b[i],mid[i]))return bad;
                pending.push_back({mid,std::move(leaf.b),leaf.depth+1});
                pending.push_back({std::move(leaf.a),std::move(mid),leaf.depth+1});
                ++leaves;continue;
            }
            const double width=std::ldexp(1.,-static_cast<int>(leaf.depth));
            double normalized_upper=0;
            if(affine){
                if(!evaluate(leaf.a,r0)||!evaluate(leaf.b,r1))return bad;
                lines.clear();double p=0,q=0;
                for(std::size_t i=0;i<n;++i){
                    lines.push_back({r0[i].lo,r1[i].lo});lines.push_back({r0[i].hi,r1[i].hi});
                    p=std::max(p,abs_upper(r0[i]));q=std::max(q,abs_upper(r1[i]));
                }
                // Endpoint chord is a sound independent fallback.
                double hp,hq,chord;
                if(!upper_product(p,.5,hp)||!upper_product(q,.5,hq)||!upper_sum(hp,hq,chord)){
                    // Trivial max bound still finite and sound on affine leaf.
                    chord=std::max(p,q);
                }
                const auto env=enclose_affine_absolute_envelope(lines,o.affine_options);
                normalized_upper=chord;
                if(env.status==CertifiedEnvelopeStatus::Enclosed||env.status==CertifiedEnvelopeStatus::BudgetLimited){
                    normalized_upper=std::min(chord,env.upper);
                    if(env.status==CertifiedEnvelopeStatus::BudgetLimited){limited=true;++ledger.inner_limited_leaves;}
                }else{limited=true;++ledger.inner_limited_leaves;}
                ++ledger.affine_leaves;
            }else{
                // Hinge status unresolved: interval hull of whole segment
                // gives a rectangle upper for every point, not merely endpoints.
                for(std::size_t i=0;i<n;++i)states[i]=hull(leaf.a[i],leaf.b[i]);
                if(!evaluate(states,r0))return bad;
                for(const auto& x:r0)normalized_upper=std::max(normalized_upper,abs_upper(x));
                limited=true;++ledger.ambiguous_leaves;
            }
            double time_width,upper;
            if(!upper_product(s.duration,width,time_width)||!upper_product(normalized_upper,time_width,upper)||
               !upper_sum(ledger.integral_upper,upper,ledger.integral_upper))return bad;
        }
        if(!upper_sum(accumulated,ledger.integral_upper,accumulated))return bad;
        ledger.accumulated_error_upper=accumulated;result.push_back(ledger);
    }
    return {limited?CertifiedTimeStatus::BudgetLimited:CertifiedTimeStatus::Certified,
            std::move(result),accumulated,rows};
}
}
