#include "toxal/linalg/csr_goal_certificate.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using detail::ExactAccumulator;
struct Interval { double lo,hi; };
double outer(double x,bool high){
    if(!std::isfinite(x))throw std::overflow_error("Goal certificate range.");
    const double y=std::nextafter(x,high?INFINITY:-INFINITY);
    if(!std::isfinite(y))throw std::overflow_error("Goal certificate enclosure range.");
    return y;
}
Interval exact_bounds(const ExactAccumulator& p,const ExactAccumulator& n){
    if(p==n)return {0,0};
    const double x=detail::round_exact_difference(p,n);
    return {outer(x,false),outer(x,true)};
}
Interval plus(Interval a,Interval b){
    if(a.lo==0&&a.hi==0)return b;
    if(b.lo==0&&b.hi==0)return a;
    return {outer(a.lo+b.lo,false),outer(a.hi+b.hi,true)};
}
Interval times(Interval a,double b){
    if(b==0||(a.lo==0&&a.hi==0))return {0,0};
    return {outer((b>0?a.lo:a.hi)*b,false),outer((b>0?a.hi:a.lo)*b,true)};
}
double magnitude(Interval a){return std::max(std::abs(a.lo),std::abs(a.hi));}
double weighted_norm_bound(std::span<const Interval> r,std::span<const double> d){
    // Sum individual outward upper bounds using positive arithmetic.
    // Scale by sqrt(d) before squaring to avoid unnecessary r*r overflow.
    double total=0;
    for(std::size_t i=0;i<r.size();++i){
        const double m=magnitude(r[i]);if(m==0)continue;
        const double root=outer(std::sqrt(d[i]),false);
        if(root<=0)throw std::overflow_error("Goal certificate root enclosure.");
        const double q=outer(m/root,true);
        total=outer(total+outer(q*q,true),true);
    }
    return total==0?0:outer(std::sqrt(total),true);
}
bool finite(std::span<const double> v){return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});}
}
GoalCertificate certify_csr_goal(const CsrMatrix& a,std::span<const double> b,
    std::span<const double> c,std::span<const double> x,std::span<const double> z,
    std::span<const double> w){
    const auto n=a.rows();
    if(n==0||a.columns()!=n||b.size()!=n||c.size()!=n||x.size()!=n||z.size()!=n||
        (!w.empty()&&w.size()!=n)||!finite(b)||!finite(c)||!finite(x)||!finite(z)||!finite(w)||
        std::any_of(w.begin(),w.end(),[](double t){return t<=0;})||std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Goal certificate requires symmetric nonempty CSR, matching finite vectors, positive weights and nearest rounding.");
    volatile double smallest=std::numeric_limits<double>::denorm_min();
    volatile double twice=smallest+smallest;
    if(!(twice>0)||twice!=2*std::numeric_limits<double>::denorm_min())
        throw std::invalid_argument("Goal certificate requires gradual underflow.");
    a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        if(!std::isfinite(v)||a.at(j,i)!=v)throw std::invalid_argument("Goal certificate requires finite exact symmetry.");
    });
    auto weight=[&](std::size_t i){return w.empty()?1.:w[i];};
    GoalCertificate out;
    try {
        // One row at a time: constant-size exact accumulators.
        std::vector<Interval> r(n),s(n);
        std::vector<double> d(n);
        ExactAccumulator rp{},rn{},sp{},sn{},dp{},dn{};
        std::size_t row=0;
        auto init=[&]{rp.fill(0);rn.fill(0);sp.fill(0);sn.fill(0);dp.fill(0);dn.fill(0);
            detail::add_exact_product(rp,rn,b[row],1);
            detail::add_exact_product(sp,sn,c[row],1);};
        bool positive=true;
        auto finish=[&]{
            r[row]=exact_bounds(rp,rn);s[row]=exact_bounds(sp,sn);
            const auto margin=exact_bounds(dp,dn);
            if(!(margin.lo>0)){positive=false;return;}
            d[row]=outer(margin.lo/weight(row),false);
            if(!(d[row]>0))positive=false;
        };
        init();
        a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
            while(row<i){finish();++row;init();}
            detail::add_exact_product(rp,rn,-v,x[j]);
            detail::add_exact_product(sp,sn,-v,z[j]);
            detail::add_exact_product(dp,dn,i==j?v:-std::abs(v),weight(j));
        });
        while(row<n){finish();++row;if(row<n)init();}
        if(!positive)return out;
        ExactAccumulator cp{},cn{};
        for(std::size_t i=0;i<n;++i)detail::add_exact_product(cp,cn,c[i],x[i]);
        auto center=exact_bounds(cp,cn);
        for(std::size_t i=0;i<n;++i)center=plus(center,times(r[i],z[i]));
        const double pr=weighted_norm_bound(r,d),du=weighted_norm_bound(s,d);
        const double rad=(pr==0||du==0)?0:outer(pr*du,true);
        out.lower=rad==0?center.lo:outer(center.lo-rad,false);
        out.upper=rad==0?center.hi:outer(center.hi+rad,true);
        out.correction_lower=center.lo;out.correction_upper=center.hi;out.error_radius=rad;
        out.minimum_diagonal_lower=*std::min_element(d.begin(),d.end());
        out.primal_weighted_norm_upper=pr;out.dual_weighted_norm_upper=du;
        out.status=GoalCertificateStatus::Certified;
        return out;
    }catch(const std::overflow_error&){out={};out.status=GoalCertificateStatus::ArithmeticRange;return out;}
}
}
