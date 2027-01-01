#include "toxal/linalg/verified_gmres.hpp"
#include "csr_exact_dot.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::linalg {
namespace {
using detail::ExactAccumulator;

bool less(const ExactAccumulator& a,const ExactAccumulator& b) {
    const auto end=detail::differing_limb_end(a,b);
    return end!=0 && a[end-1]<b[end-1];
}
bool finite(std::span<const double> v) {
    return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});
}
ExactAccumulator scalar_product(double a,double b) {
    ExactAccumulator positive{},negative{};
    detail::add_exact_product(positive,negative,a,b);
    return positive;
}
ExactMagnitudeBracket bracket(const ExactAccumulator& a) {
    const double v=detail::round_exact_accumulator(a,false);
    if(!std::isfinite(v)) return {std::numeric_limits<double>::max(),v};
    const auto round=scalar_product(v,1);
    if(less(round,a)) return {v,std::nextafter(v,std::numeric_limits<double>::infinity())};
    if(less(a,round)) return {std::nextafter(v,0.0),v};
    return {v,v};
}

struct Audit {
    ExactAccumulator infinity{};
    std::vector<double> defect;
    bool rounded_finite{true};
};

Audit audit(const CsrMatrix& a,std::span<const double> b,std::span<const double> x) {
    Audit out;
    out.defect.resize(b.size());
    ExactAccumulator positive{},negative{};
    std::size_t row=0;
    detail::add_exact_product(positive,negative,b[0],1);
    const auto finish=[&] {
        const auto end=detail::differing_limb_end(positive,negative);
        const bool sign=end!=0 && negative[end-1]>positive[end-1];
        const auto magnitude=sign?detail::subtract_accumulators(negative,positive,end)
                                 :detail::subtract_accumulators(positive,negative,end);
        if(less(out.infinity,magnitude))out.infinity=magnitude;
        out.defect[row]=detail::round_exact_accumulator(magnitude,sign,end);
        out.rounded_finite &= std::isfinite(out.defect[row]);
        ++row;
        positive.fill(0);negative.fill(0);
        if(row<b.size())detail::add_exact_product(positive,negative,b[row],1);
    };
    a.for_each_nonzero([&](auto i,auto j,double v){
        while(row<i)finish();
        detail::add_exact_product(positive,negative,-v,x[j]);
    });
    while(row<b.size())finish();
    return out;
}

bool supported(PreconditionerType p) {
    return p==PreconditionerType::None||p==PreconditionerType::Jacobi
        ||p==PreconditionerType::IncompleteLu0||p==PreconditionerType::SafeguardedIncompleteLu0;
}

void accumulate_counter(std::size_t& n,std::size_t increment=1) {
    if(increment>std::numeric_limits<std::size_t>::max()-n)
        throw std::overflow_error("Verified GMRES counter overflow.");
    n+=increment;
}
}
VerifiedGmresResult solve_verified_gmres(const CsrMatrix& a,std::span<const double> b,
    const VerifiedGmresOptions& o,std::span<const double> initial) {
    if(std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Verified GMRES requires nearest rounding.");
    // The exact row accumulators are bitwise, but conversion, candidate
    // updates, and the inner solver require ordinary gradual underflow.
    volatile double normal=std::numeric_limits<double>::min(), half=.5;
    volatile double tiny=std::numeric_limits<double>::denorm_min(), two=2.;
    const double subnormal=normal*half, doubled=tiny*two;
    if(std::bit_cast<std::uint64_t>(subnormal)!=(std::uint64_t{1}<<51)
        ||std::bit_cast<std::uint64_t>(doubled)!=2)
        throw std::invalid_argument("Verified GMRES requires gradual underflow.");
    const auto n=a.rows();
    if(!n||a.columns()!=n||b.size()!=n||(!initial.empty()&&initial.size()!=n)
        ||!finite(b)||!finite(initial)||!o.outer_limit||!o.inner_limit||!o.restart
        ||o.backtrack_limit>52||!std::isfinite(o.relative_tolerance)
        ||!std::isfinite(o.absolute_tolerance)||o.relative_tolerance<0||o.relative_tolerance>=1
        ||o.absolute_tolerance<0||(o.relative_tolerance==0&&o.absolute_tolerance==0)
        ||!(o.inner_relative_tolerance>0&&o.inner_relative_tolerance<1)
        ||!supported(o.preconditioner))
        throw std::invalid_argument("Invalid verified GMRES problem/options.");
    a.for_each_nonzero([](auto,auto,double v){
        if(!std::isfinite(v))throw std::invalid_argument("Non-finite verified GMRES matrix entry.");
    });
    double bnorm=0;
    for(double v:b)bnorm=std::max(bnorm,std::abs(v));
    auto target=scalar_product(o.absolute_tolerance,1);
    const auto relative=scalar_product(o.relative_tolerance,bnorm);
    if(less(target,relative))target=relative;
    VerifiedGmresResult out;
    out.target=bracket(target);
    out.solution.assign(n,0);
    if(!initial.empty())std::copy(initial.begin(),initial.end(),out.solution.begin());
    auto current=audit(a,b,out.solution);
    out.residual_evaluations=1;
    out.initial_residual=out.final_residual=bracket(current.infinity);
    const auto done=[&] {return !less(target,current.infinity);};
    const auto converge=[&] {out.converged=true;out.status=VerifiedGmresStatus::Converged;};
    if(done()){converge();return out;}

    const GmresOptions inner{{o.inner_limit,o.inner_relative_tolerance,0,o.preconditioner},o.restart};
    for(std::size_t step=0;step<o.outer_limit;++step) {
        if(!current.rounded_finite ||
           std::all_of(current.defect.begin(),current.defect.end(),[](double v){return v==0;})){
            out.status=VerifiedGmresStatus::DefectOutsideBinary64;return out;
        }
        SolverResult correction;
        VerifiedGmresStep record{};
        record.residual=out.final_residual;
        try{correction=solve_gmres(a,current.defect,inner);}
        catch(const std::runtime_error&){
            out.status=VerifiedGmresStatus::InnerBreakdown;out.steps.push_back(record);return out;
        }
        record.inner_iterations=correction.iterations;record.inner_converged=correction.converged;
        accumulate_counter(out.total_inner_iterations,correction.iterations);
        const bool usable_limit=correction.iterations==o.inner_limit &&
            correction.message=="GMRES reached the maximum Arnoldi iteration count before convergence.";
        if((!correction.converged&&!usable_limit)||correction.solution.size()!=n||!finite(correction.solution)){
            out.status=VerifiedGmresStatus::InnerBreakdown;out.steps.push_back(record);return out;
        }
        std::vector<double> candidate(n);
        for(std::size_t trial=0;trial<=o.backtrack_limit;++trial){
            const double alpha=std::scalbn(1.,-static_cast<int>(trial));
            for(std::size_t i=0;i<n;++i)candidate[i]=std::fma(alpha,correction.solution[i],out.solution[i]);
            if(!finite(candidate)||candidate==out.solution)continue;
            accumulate_counter(record.trial_evaluations);accumulate_counter(out.residual_evaluations);
            auto next=audit(a,b,candidate);
            if(less(next.infinity,current.infinity)){
                out.solution.swap(candidate);current=std::move(next);
                record.accepted=true;record.scale=alpha;
                record.residual=out.final_residual=bracket(current.infinity);break;
            }
        }
        out.steps.push_back(record);
        if(!record.accepted){out.status=VerifiedGmresStatus::RepresentableStagnation;return out;}
        if(done()){converge();return out;}
    }
    return out;
}
} // namespace toxal::linalg
