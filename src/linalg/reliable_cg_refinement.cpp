#include "toxal/linalg/reliable_cg_refinement.hpp"
#include "csr_exact_dot.hpp"
#include "krylov_norm.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool finite(std::span<const double> x){
    return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
}
void check_rounding(){
    if(std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("Exact CSR residual requires nearest rounding.");
}
double residual_norm(std::span<const double> x){
    const double n=detail::euclidean_norm(x);
    if(!std::isfinite(n))throw std::overflow_error("Exact fused residual norm exceeds finite range.");
    return n;
}
}
std::vector<double> exact_csr_residual(const CsrMatrix& a,std::span<const double> b,std::span<const double> x){
    check_rounding();
    if(b.size()!=a.rows()||x.size()!=a.columns()||!finite(b)||!finite(x))
        throw std::invalid_argument("Exact CSR residual requires matching finite vectors.");
    std::vector<double> residual(b.size());
    if(a.rows()==0)return residual;
    detail::ExactAccumulator positive{},negative{};
    std::size_t row=0;
    detail::add_exact_product(positive,negative,b[0],1);
    auto finish=[&]{
        const double v=detail::round_exact_difference(positive,negative);
        if(!std::isfinite(v))throw std::overflow_error("Exact fused CSR residual exceeds binary64 range.");
        residual[row]=v;
    };
    auto advance=[&]{
        finish();++row;positive.fill(0);negative.fill(0);
        if(row<a.rows())detail::add_exact_product(positive,negative,b[row],1);
    };
    a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        while(row<i)advance();
        if(!std::isfinite(v))throw std::invalid_argument("Nonfinite CSR entry.");
        detail::add_exact_product(positive,negative,-v,x[j]);
    });
    while(row<a.rows())advance();
    return residual;
}
RefinedCgResult solve_refined_conjugate_gradient(const CsrMatrix& a,std::span<const double> b,
    const RefinedCgOptions&o,std::span<const double> initial){
    check_rounding();const auto n=a.rows();
    const auto fraction=[](double v){return std::isfinite(v)&&v>0&&v<1;};
    if(!n||a.columns()!=n||b.size()!=n||(!initial.empty()&&initial.size()!=n)||
       !finite(b)||!finite(initial)||!o.maximum_outer_iterations||!o.maximum_inner_iterations||
       o.maximum_backtracks>52||!std::isfinite(o.relative_tolerance)||!std::isfinite(o.absolute_tolerance)||
       o.relative_tolerance<0||o.absolute_tolerance<0||(o.relative_tolerance==0&&o.absolute_tolerance==0)||
       !fraction(o.inner_relative_tolerance)||!fraction(o.minimum_relative_residual_decrease))
        throw std::invalid_argument("Invalid exact-residual CG refinement problem/options.");
    if(o.preconditioner!=PreconditionerType::None&&o.preconditioner!=PreconditionerType::Jacobi&&
       o.preconditioner!=PreconditionerType::IncompleteCholesky0&&o.preconditioner!=PreconditionerType::ShiftedIncompleteCholesky0)
        throw std::invalid_argument("Unsupported refined CG preconditioner.");
    for(double d:a.diagonal())if(!(d>0)||!std::isfinite(d))
        throw std::invalid_argument("Refined CG requires positive finite diagonal.");
    a.for_each_nonzero([&](auto i,auto j,double v){
        if(!std::isfinite(v)||a.at(j,i)!=v)throw std::invalid_argument("Refined CG requires exactly symmetric finite matrix.");
    });
    RefinedCgResult result;result.solution.assign(n,0);
    if(!initial.empty())std::copy(initial.begin(),initial.end(),result.solution.begin());
    auto defect=exact_csr_residual(a,b,result.solution);result.residual_evaluations=1;
    result.initial_exact_residual=result.final_exact_residual=residual_norm(defect);
    result.target=std::max(o.absolute_tolerance,o.relative_tolerance*result.initial_exact_residual);
    if(!std::isfinite(result.target))throw std::overflow_error("Refinement residual target exceeds range.");
    auto converge=[&]{result.status=RefinedCgStatus::Converged;result.converged=true;};
    if(result.final_exact_residual<=result.target){converge();return result;}
    SolverOptions inner{o.maximum_inner_iterations,o.inner_relative_tolerance,0,o.preconditioner};
    CachedConjugateGradient cache;
    for(std::size_t step=0;step<o.maximum_outer_iterations;++step){
        auto correction=cache.solve(a,defect,inner);
        if(correction.iterations>std::numeric_limits<std::size_t>::max()-result.total_inner_iterations)
            throw std::overflow_error("Refinement iteration counter overflow.");
        result.total_inner_iterations+=correction.iterations;
        RefinedCgStep s{};s.inner_iterations=correction.iterations;s.inner_converged=correction.converged;
        s.previous_exact_residual=s.accepted_exact_residual=result.final_exact_residual;
        const bool usable_limit=correction.iterations==o.maximum_inner_iterations&&
            correction.message=="Maximum iteration count reached before convergence.";
        if((!correction.converged&&!usable_limit)||!finite(correction.solution)){
            result.status=RefinedCgStatus::InnerBreakdown;result.steps.push_back(s);return result;
        }
        std::vector<double> candidate(n);
        for(std::size_t trial=0;trial<=o.maximum_backtracks;++trial){
            const double alpha=std::scalbn(1.,-static_cast<int>(trial));
            for(std::size_t i=0;i<n;++i)candidate[i]=std::fma(alpha,correction.solution[i],result.solution[i]);
            if(!finite(candidate)||candidate==result.solution)continue;
            ++s.trial_evaluations;
            if(result.residual_evaluations==std::numeric_limits<std::size_t>::max())
                throw std::overflow_error("Refinement residual counter overflow.");
            ++result.residual_evaluations;
            std::vector<double> trial_defect;double trial_norm;
            try{
                trial_defect=exact_csr_residual(a,b,candidate);
                trial_norm=residual_norm(trial_defect);
            }catch(const std::overflow_error&){continue;}
            if(trial_norm<=result.target||(trial_norm<result.final_exact_residual&&
                trial_norm<=result.final_exact_residual*(1-o.minimum_relative_residual_decrease))){
                result.solution.swap(candidate);defect.swap(trial_defect);
                result.final_exact_residual=trial_norm;s.accepted=true;
                s.accepted_exact_residual=trial_norm;s.accepted_scale=alpha;break;
            }
        }
        result.steps.push_back(s);
        if(!s.accepted){result.status=RefinedCgStatus::RepresentableStagnation;return result;}
        if(result.final_exact_residual<=result.target){converge();return result;}
    }
    return result;
}
}
