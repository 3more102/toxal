#include "toxal/linalg/csr_schur_certificate.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using detail::ExactAccumulator;
bool finite(std::span<const double> v){return std::all_of(v.begin(),v.end(),[](double q){return std::isfinite(q);});}
double step(double v,bool up){
    if(!std::isfinite(v))throw std::overflow_error("Schur range");
    const double s=std::nextafter(v,up?INFINITY:-INFINITY);
    if(!std::isfinite(s))throw std::overflow_error("Schur outward range");
    return s;
}
// Exact equality (including exact zeros) is retained.
double enclosure(const ExactAccumulator& p,const ExactAccumulator& n,bool up){
    if(p==n)return 0.;
    return step(detail::round_exact_difference(p,n),up);
}
double subtract(double a,double b,bool up){
    ExactAccumulator p{},n{};
    detail::add_exact_product(p,n,a,1.);
    detail::add_exact_product(p,n,-b,1.);
    return enclosure(p,n,up);
}
// Round a represented matrix difference in Loewner order, not entrywise.
// Off-diagonal rounding error is dominated by an outward diagonal row sum.
std::vector<double> difference(std::span<const double> c,std::span<const double> k,std::size_t m,bool upper){
    std::vector<double> r(m*m),pad(m);
    for(std::size_t i=0;i<m;++i)for(std::size_t j=i+1;j<m;++j){
        const auto q=i*m+j;
        const double lo=subtract(c[q],k[q],false),hi=subtract(c[q],k[q],true);
        const double mid=std::midpoint(lo,hi);
        r[q]=r[j*m+i]=mid;
        const double e=std::max(mid==lo?0.:step(mid-lo,true),mid==hi?0.:step(hi-mid,true));
        if(e>0){pad[i]=step(pad[i]+e,true);pad[j]=step(pad[j]+e,true);}
    }
    for(std::size_t i=0;i<m;++i){
        const double d=subtract(c[i*m+i],k[i*m+i],upper);
        r[i*m+i]=pad[i]==0?d:step(upper?d+pad[i]:d-pad[i],upper);
    }
    return r;
}
bool psd_witness(std::span<const double> l,std::size_t m,std::span<const double> w){
    for(std::size_t i=0;i<m;++i){
        ExactAccumulator p{},n{};
        for(std::size_t j=0;j<m;++j)
            detail::add_exact_product(p,n,i==j?l[i*m+j]:-std::abs(l[i*m+j]),w.empty()?1.:w[j]);
        // Exact sign by most-significant limb comparison. No rounded cancellation.
        if(std::lexicographical_compare(p.rbegin(),p.rend(),n.rbegin(),n.rend()))return false;
    }
    return true;
}
// Use two-stage outward interval multiplication. Exact product accumulator
// accepts pairs, so first form each row-dot interval; then aggregate with z.
double quadratic(std::span<const double> a,std::span<const double> z,bool upper){
    ExactAccumulator totalp{},totaln{};
    const auto m=z.size();
    for(std::size_t i=0;i<m;++i){
        if(z[i]==0)continue;
        ExactAccumulator p{},n{};
        for(std::size_t j=0;j<m;++j)detail::add_exact_product(p,n,a[i*m+j],z[j]);
        const double r=enclosure(p,n,z[i]>0?upper:!upper);
        detail::add_exact_product(totalp,totaln,z[i],r);
    }
    return enclosure(totalp,totaln,upper);
}
}
SchurCertificate certify_csr_schur(const CsrMatrix&a,std::size_t m,std::span<const double>b,
    std::span<const double>c,std::span<const double>x,std::span<const double>iw,
    std::span<const double>pw,std::span<const double>z){
    if(m==0||m>16||c.size()!=m*m||(!pw.empty()&&pw.size()!=m)||(!z.empty()&&z.size()!=m)||
        !finite(c)||!finite(pw)||!finite(z)||
        std::any_of(pw.begin(),pw.end(),[](double q){return q<=0;})||
        (!z.empty()&&std::all_of(z.begin(),z.end(),[](double q){return q==0;})))
        throw std::invalid_argument("Schur requires finite symmetric port block, positive weights, optional nonzero probe");
    for(std::size_t i=0;i<m;++i)for(std::size_t j=i+1;j<m;++j)
        if(c[i*m+j]!=c[j*m+i])throw std::invalid_argument("Schur port block must be exactly symmetric");
    auto k=certify_csr_block_response(a,m,b,x,iw);
    SchurCertificate out;out.ports=m;
    if(k.status==BlockResponseStatus::CoercivityUnverified)return out;
    if(k.status==BlockResponseStatus::ArithmeticRange){out.status=SchurStatus::ArithmeticRange;return out;}
    try{
        out.lower=difference(c,k.upper,m,false);
        out.upper=difference(c,k.lower,m,true);
        if(!z.empty()){
            out.direction_lower=quadratic(out.lower,z,false);
            out.direction_upper=quadratic(out.upper,z,true);
        }
        if(psd_witness(out.lower,m,pw))out.sign=SchurSign::NonnegativeVerified;
        else if(!z.empty()&&out.direction_upper<0)out.sign=SchurSign::NegativeDirectionVerified;
        out.status=SchurStatus::Enclosed;
    }catch(const std::overflow_error&){out={};out.ports=m;out.status=SchurStatus::ArithmeticRange;}
    return out;
}
}
