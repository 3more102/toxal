#include "toxal/linalg/csr_condition_bounds.hpp"
#include "csr_exact_dot.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using W=long double;
constexpr W infinity=std::numeric_limits<W>::infinity();
W down(W x){return x>0?std::nextafter(x,0.L):0;}
W up(W x){return std::nextafter(x,infinity);}
struct Bounds{W lower{},upper{};};
void add(Bounds& b,Bounds v){
    if(v.lower>0)b.lower=down(b.lower+v.lower);
    if(v.upper>0)b.upper=up(b.upper+v.upper);
}
double lower_double(W x){
    if(x>std::numeric_limits<double>::max())return std::numeric_limits<double>::max();
    auto d=static_cast<double>(x);if(static_cast<W>(d)>x)d=std::nextafter(d,0.);
    return d;
}
double upper_double(W x){
    if(!std::isfinite(x)||x>std::numeric_limits<double>::max())return std::numeric_limits<double>::infinity();
    auto d=static_cast<double>(x);if(static_cast<W>(d)<x)d=std::nextafter(d,std::numeric_limits<double>::infinity());
    return d;
}
Bounds norm1(std::span<const double>x){
    Bounds b;for(double v:x){const W a=std::abs(v);add(b,{a,a});}return b;
}
struct Row {Bounds absolute;int sign{};};
Row exact_row(const detail::ExactAccumulator&p,const detail::ExactAccumulator&m){
    auto k=detail::differing_limb_end(p,m);
    if(!k)return {};
    int sign=p[k-1]>m[k-1]?1:-1;
    const double d=std::abs(detail::round_exact_difference(p,m));
    const double lo=std::nextafter(d,0.),hi=std::nextafter(d,std::numeric_limits<double>::infinity());
    return {{lo,hi},sign};
}
template<class F>void product_rows(const CsrMatrix&a,std::span<const double>x,bool compare,F&& fn){
    detail::ExactAccumulator positive{},negative{};std::size_t row=0;
    auto finish=[&]{fn(exact_row(positive,negative));positive.fill(0);negative.fill(0);++row;};
    a.for_each_nonzero([&](auto i,auto j,double v){
        while(row<i)finish();
        const double coeff=compare&&i!=j?-std::abs(v):v;
        detail::add_exact_product(positive,negative,coeff,x[j]);
    });
    while(row<a.rows())finish();
}
bool normalize(std::vector<double>& x){
    double maximum=0;
    for(double v:x){if(!std::isfinite(v))return false;maximum=std::max(maximum,std::abs(v));}
    if(maximum==0)return false;
    for(auto&v:x)v/=maximum;
    return true;
}
}
CsrConditionBounds estimate_symmetric_csr_condition_bounds(const CsrMatrix&a,const CsrConditionOptions&o){
    if(std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("Condition bounds require nearest rounding.");
    const auto n=a.rows();
    if(!n||a.columns()!=n||!o.maximum_probe_rounds||o.maximum_probe_rounds>64||!o.maximum_cg_iterations||
       !std::isfinite(o.probe_relative_tolerance)||o.probe_relative_tolerance<=0||o.probe_relative_tolerance>=1)
        throw std::invalid_argument("Invalid condition diagnostic dimensions/options.");
    for(double v:a.diagonal())if(!std::isfinite(v)||!(v>0))
        throw std::invalid_argument("Condition diagnostic requires a positive finite diagonal.");
    std::vector<Bounds> row_norms(n);
    a.for_each_nonzero([&](auto i,auto j,double v){
        if(!std::isfinite(v)||a.at(j,i)!=v)throw std::invalid_argument("Condition bounds require exact symmetry.");
        const W av=std::abs(v);add(row_norms[i],{av,av});
    });
    Bounds norm;for(auto b:row_norms){norm.lower=std::max(norm.lower,b.lower);norm.upper=std::max(norm.upper,b.upper);}
    CsrConditionBounds result;
    result.matrix_norm_one_lower=lower_double(norm.lower);result.matrix_norm_one_upper=upper_double(norm.upper);
    auto lower=[&](std::vector<double>x){
        if(result.exact_null_witness||!normalize(x))return;
        ++result.lower_candidates;
        const auto xn=norm1(x);Bounds ax;bool zero=true;
        product_rows(a,x,false,[&](Row r){zero=zero&&r.sign==0;add(ax,r.absolute);});
        if(zero){
            result.exact_null_witness=true;result.condition_lower=std::numeric_limits<double>::infinity();
            result.lower_witness=std::move(x);result.condition_upper.reset();result.upper_witness.clear();return;
        }
        if(!(ax.upper>0)||!std::isfinite(ax.upper))return;
        const double candidate=lower_double(down(down(norm.lower*xn.lower)/ax.upper));
        if(candidate>result.condition_lower){result.condition_lower=candidate;result.lower_witness=std::move(x);}
    };
    auto upper=[&](std::vector<double> w,bool scaled){
        if(result.exact_null_witness||!normalize(w)||
           std::any_of(w.begin(),w.end(),[](double v){return !(v>0);}))return;
        ++result.upper_witness_assessments;
        W minimum=infinity;bool valid=true;
        product_rows(a,w,true,[&](Row r){
            if(r.sign<=0||!(r.absolute.lower>0))valid=false;
            minimum=std::min(minimum,r.absolute.lower);
        });
        if(!valid||!(minimum>0)||!std::isfinite(minimum))return;
        const W maximum=*std::max_element(w.begin(),w.end());
        const double candidate=upper_double(up(up(norm.upper*maximum)/minimum));
        if(std::isfinite(candidate)&&(!result.condition_upper||candidate<*result.condition_upper)){
            result.condition_upper=candidate;result.upper_witness=std::move(w);result.upper_uses_scaled_witness=scaled;
        }
    };
    std::vector<double> ones(n,1),alternating(n);
    for(std::size_t i=0;i<n;++i)alternating[i]=i%2?-1:1;
    lower(ones);lower(alternating);upper(ones,false);
    if(result.exact_null_witness)return result;
    SolverOptions opts{o.maximum_cg_iterations,o.probe_relative_tolerance,0,PreconditionerType::Jacobi};
    auto solve=[&](const CsrMatrix&A,std::span<const double>b,bool comparison){
        if(comparison)++result.comparison_solves;else ++result.native_probe_solves;
        try{
            auto r=solve_conjugate_gradient(A,b,opts);
            if(!comparison&&r.converged)++result.native_probe_converged;
            return std::move(r.solution);
        }catch(const std::overflow_error&){return std::vector<double>{};}
    };
    if(o.try_comparison_scaled_witness){
        std::vector<Triplet> triplets;triplets.reserve(a.non_zeros());
        a.for_each_nonzero([&](auto i,auto j,double v){triplets.push_back({i,j,i==j?v:-std::abs(v)});});
        auto comparison=CsrMatrix::from_triplets(n,n,triplets);
        auto w=solve(comparison,ones,true);
        if(w.size()==n)upper(std::move(w),true);
    }
    std::vector<double> probe(n,1./static_cast<double>(n));std::size_t preceding=n;
    for(std::size_t round=0;round<o.maximum_probe_rounds&&!result.exact_null_witness;++round){
        auto y=solve(a,probe,false);if(y.size()!=n||!normalize(y))break;
        lower(y);if(result.exact_null_witness)break;
        for(auto&v:y)v=v<0?-1.:1.;
        auto z=solve(a,y,false);if(z.size()!=n||!normalize(z))break;
        lower(z);if(result.exact_null_witness)break;
        const auto j=static_cast<std::size_t>(std::max_element(z.begin(),z.end(),[](double l,double r){return std::abs(l)<std::abs(r);})-z.begin());
        if(j==preceding)break;
        preceding=j;std::fill(probe.begin(),probe.end(),0);probe[j]=1;
        lower(probe);
    }
    if(result.condition_upper&&*result.condition_upper<result.condition_lower)
        throw std::runtime_error("Inconsistent condition enclosures.");
    return result;
}
}
