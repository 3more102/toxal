#include "toxal/linalg/csr_block_response.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using detail::ExactAccumulator;
struct I{double lo,hi;};
bool zero(I a){return a.lo==0&&a.hi==0;}
double outward(double a,bool up){
    if(!std::isfinite(a))throw std::overflow_error("Block response arithmetic range.");
    const double b=std::nextafter(a,up?INFINITY:-INFINITY);
    if(!std::isfinite(b))throw std::overflow_error("Block response enclosure range.");
    return b;
}
I exact(const ExactAccumulator&p,const ExactAccumulator&n){
    if(p==n)return {0,0};
    const double v=detail::round_exact_difference(p,n);
    return {outward(v,false),outward(v,true)};
}
I add(I a,I b){
    if(zero(a))return b;
    if(zero(b))return a;
    return {outward(a.lo+b.lo,false),outward(a.hi+b.hi,true)};
}
I scale(I a,double b){
    if(zero(a)||b==0)return {0,0};
    return {outward((b>0?a.lo:a.hi)*b,false),outward((b>0?a.hi:a.lo)*b,true)};
}
I product(I a,I b){
    if(zero(a)||zero(b))return {0,0};
    const double terms[]{a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
    for(double v:terms)if(!std::isfinite(v))throw std::overflow_error("Block response product range.");
    auto [lo,hi]=std::minmax_element(std::begin(terms),std::end(terms));
    return {outward(*lo,false),outward(*hi,true)};
}
I quotient(I a,double d){
    if(zero(a))return a;
    return {outward(a.lo/d,false),outward(a.hi/d,true)};
}
I intersection(I a,I b){
    I r{std::max(a.lo,b.lo),std::min(a.hi,b.hi)};
    if(r.lo>r.hi)throw std::overflow_error("Block response inconsistent symmetric arithmetic.");
    return r;
}
bool finite(std::span<const double>x){
    return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
}
// For every represented symmetric S within element intervals I_ij, choose
// off-diagonal midpoint values and pad the diagonal by an outward upper
// bound on the row's off-diagonal discrepancy. The resulting S-L or U-S
// is symmetric weakly diagonally dominant with nonnegative diagonal.
std::vector<double> padded(std::span<const I> a,std::size_t m,bool upper){
    std::vector<double> r(m*m,0),pad(m,0);
    for(std::size_t i=0;i<m;++i)for(std::size_t j=i+1;j<m;++j){
        const auto t=a[i*m+j];const double c=std::midpoint(t.lo,t.hi);
        const double left=c==t.lo?0:outward(c-t.lo,true);
        const double right=c==t.hi?0:outward(t.hi-c,true);
        const double e=std::max(left,right);
        r[i*m+j]=r[j*m+i]=c;
        if(e>0){pad[i]=outward(pad[i]+e,true);pad[j]=outward(pad[j]+e,true);}
    }
    for(std::size_t i=0;i<m;++i){
        const double d=upper?a[i*m+i].hi:a[i*m+i].lo;
        r[i*m+i]=pad[i]==0?d:outward(upper?d+pad[i]:d-pad[i],upper);
    }
    return r;
}
}
BlockResponseCertificate certify_csr_block_response(const CsrMatrix&a,std::size_t m,
    std::span<const double>b,std::span<const double>x,std::span<const double>w){
    const auto n=a.rows();
    if(n==0||a.columns()!=n||m==0||m>16||n>std::numeric_limits<std::size_t>::max()/m||
        b.size()!=n*m||x.size()!=n*m||(!w.empty()&&w.size()!=n)||
        !finite(b)||!finite(x)||!finite(w)||
        std::any_of(w.begin(),w.end(),[](double q){return q<=0;})||std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Block response requires square nonempty CSR, 1--16 finite matching RHS/trials, positive weights and nearest rounding.");
    volatile double sub=std::numeric_limits<double>::denorm_min();
    volatile double twice=sub+sub;
    if(!(twice>0)||twice!=2*std::numeric_limits<double>::denorm_min())
        throw std::invalid_argument("Block response requires gradual underflow.");
    a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        if(!std::isfinite(v)||a.at(j,i)!=v)throw std::invalid_argument("Block response requires finite exact symmetry.");
    });
    BlockResponseCertificate out;out.columns=m;
    auto weight=[&](std::size_t i){return w.empty()?1.:w[i];};
    try{
        std::vector<double>d(n);
        std::size_t row=0;bool positive=true;
        ExactAccumulator dp{},dn{};
        auto finish_margin=[&]{
            auto v=exact(dp,dn);
            if(!(v.lo>0)){positive=false;return;}
            d[row]=outward(v.lo/weight(row),false);
            if(!(d[row]>0))positive=false;
        };
        a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
            while(row<i){finish_margin();++row;dp.fill(0);dn.fill(0);}
            detail::add_exact_product(dp,dn,i==j?v:-std::abs(v),weight(j));
        });
        while(row<n){finish_margin();++row;dp.fill(0);dn.fill(0);}
        if(!positive)return out;
        std::vector<I>res(n*m);
        for(std::size_t k=0;k<m;++k){
            row=0;ExactAccumulator rp{},rn{};
            auto init=[&]{rp.fill(0);rn.fill(0);detail::add_exact_product(rp,rn,b[k*n+row],1);};
            auto finish=[&]{res[k*n+row]=exact(rp,rn);};
            init();
            a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
                while(row<i){finish();++row;init();}
                detail::add_exact_product(rp,rn,-v,x[k*n+j]);
            });
            while(row<n){finish();++row;if(row<n)init();}
        }
        std::vector<I>center(m*m),gram(m*m),sum(m*m);
        auto one_orientation=[&](std::size_t i,std::size_t j){
            ExactAccumulator p{},q{};
            for(std::size_t k=0;k<n;++k)detail::add_exact_product(p,q,x[i*n+k],b[j*n+k]);
            auto t=exact(p,q);
            for(std::size_t k=0;k<n;++k)t=add(t,scale(res[i*n+k],x[j*n+k]));
            return t;
        };
        for(std::size_t i=0;i<m;++i)for(std::size_t j=i;j<m;++j){
            auto l=one_orientation(i,j);
            if(i!=j)l=intersection(l,one_orientation(j,i));
            I g{0,0};
            for(std::size_t k=0;k<n;++k){
                auto p=product(res[i*n+k],res[j*n+k]);
                if(i==j)p.lo=std::max(0.,p.lo);
                g=add(g,quotient(p,d[k]));
            }
            center[i*m+j]=center[j*m+i]=l;
            gram[i*m+j]=gram[j*m+i]=g;
            sum[i*m+j]=sum[j*m+i]=add(l,g);
        }
        out.lower=padded(center,m,false);
        out.upper=padded(sum,m,true);
        out.residual_upper=padded(gram,m,true);
        out.minimum_diagonal_lower=*std::min_element(d.begin(),d.end());
        out.status=BlockResponseStatus::Certified;return out;
    }catch(const std::overflow_error&){out={};out.columns=m;out.status=BlockResponseStatus::ArithmeticRange;return out;}
}
}
