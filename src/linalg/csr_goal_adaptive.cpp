#include "toxal/linalg/csr_goal_adaptive.hpp"
#include "toxal/linalg/reliable_cg_refinement.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::linalg {
namespace {
bool finite(std::span<const double> x){
    return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
}
double width(double lower,double upper){
    // Upper-rounded full width, also on cancellation/subnormal edges.
    if(lower==upper)return 0;
    return std::nextafter(upper-lower,std::numeric_limits<double>::infinity());
}
struct Correction { std::vector<double> delta; bool attempted{},usable{};std::size_t iterations{}; };
}
AdaptiveGoalResult solve_adaptive_csr_goal(const CsrMatrix&a,std::span<const double>b,
    std::span<const double>c,const AdaptiveGoalOptions&o,std::span<const double>w,
    std::span<const double>initial_x,std::span<const double>initial_z){
    const auto n=a.rows();
    if((!initial_x.empty()&&initial_x.size()!=n)||(!initial_z.empty()&&initial_z.size()!=n)||
        !finite(initial_x)||!finite(initial_z)||!std::isfinite(o.absolute_width_tolerance)||
        o.absolute_width_tolerance<0||!std::isfinite(o.inner_relative_tolerance)||
        o.inner_relative_tolerance<=0||o.inner_relative_tolerance>=1||!o.maximum_rounds||
        o.maximum_rounds>1000||!o.maximum_inner_iterations||o.maximum_inner_iterations>100000||
        o.total_iteration_budget>200000000||o.maximum_backtracks>12||
        (o.preconditioner!=PreconditionerType::None&&o.preconditioner!=PreconditionerType::Jacobi))
        throw std::invalid_argument("Adaptive goal options require bounded positive rounds/inner steps, finite width, inner tolerance in (0,1), and None/Jacobi preconditioning.");
    AdaptiveGoalResult out;
    out.primal.assign(n,0);out.dual.assign(n,0);
    if(!initial_x.empty())std::copy(initial_x.begin(),initial_x.end(),out.primal.begin());
    if(!initial_z.empty())std::copy(initial_z.begin(),initial_z.end(),out.dual.begin());
    out.last_certificate=certify_csr_goal(a,b,c,out.primal,out.dual,w);out.certificate_evaluations=1;
    if(out.last_certificate.status!=GoalCertificateStatus::Certified)return out;
    out.enclosure_available=true;out.lower=out.last_certificate.lower;out.upper=out.last_certificate.upper;
    out.width_upper=width(out.lower,out.upper);
    auto met=[&]{return out.width_upper<=o.absolute_width_tolerance;};
    if(met()){out.status=AdaptiveGoalStatus::GoalMet;return out;}
    auto get_correction=[&](std::span<const double>rhs,std::span<const double>guess){
        Correction r;
        if(out.inner_iterations>=o.total_iteration_budget)return r;
        r.attempted=true;
        const auto maximum=std::min(o.maximum_inner_iterations,o.total_iteration_budget-out.inner_iterations);
        try{
            auto defect=exact_csr_residual(a,rhs,guess);
            if(std::all_of(defect.begin(),defect.end(),[](double d){return d==0;})){
                r.delta.assign(n,0);r.usable=true;return r;
            }
            const SolverOptions opt{maximum,o.inner_relative_tolerance,0,o.preconditioner};
            auto candidate=solve_conjugate_gradient(a,defect,opt);
            if(candidate.iterations>maximum)throw std::logic_error("Native CG exceeded requested iteration cap.");
            r.iterations=candidate.iterations;out.inner_iterations+=r.iterations;
            r.usable=(candidate.converged||(candidate.iterations==maximum&&
              candidate.message=="Maximum iteration count reached before convergence."))&&candidate.solution.size()==n&&finite(candidate.solution);
            if(r.usable)r.delta=std::move(candidate.solution);
        }catch(const std::overflow_error&){r.usable=false;}
        return r;
    };
    for(std::size_t round=0;round<o.maximum_rounds;++round){
        if(out.inner_iterations>=o.total_iteration_budget){
            out.status=AdaptiveGoalStatus::IterationBudget;return out;
        }
        Correction p,q;
        // With a scarce last budget, service the larger weighted residual first.
        // Normally both sides are attempted, then actual interval shrink decides.
        if(out.last_certificate.primal_weighted_norm_upper>=out.last_certificate.dual_weighted_norm_upper){
            p=get_correction(b,out.primal);q=get_correction(c,out.dual);
        }else{q=get_correction(c,out.dual);p=get_correction(b,out.primal);}
        AdaptiveGoalStep step;
        step.primal_iterations=p.iterations;step.dual_iterations=q.iterations;
        step.primal_attempted=p.attempted;step.dual_attempted=q.attempted;
        step.primal_usable=p.usable;step.dual_usable=q.usable;
        step.previous_width_upper=step.width_upper=out.width_upper;
        step.lower=out.lower;step.upper=out.upper;
        std::vector<double> best_x,best_z;
        GoalCertificate best_cert;
        bool conflict=false;
        // All choices start from the last committed pair; rejected trials
        // cannot change the published interval, residuals or solution vectors.
        for(std::size_t trial=0;trial<=o.maximum_backtracks;++trial){
            const double alpha=std::scalbn(1.,-static_cast<int>(trial));
            for(auto choice:{GoalCorrection::Primal,GoalCorrection::Dual,GoalCorrection::Both}){
                const bool px=choice!=GoalCorrection::Dual,dz=choice!=GoalCorrection::Primal;
                if((px&&!p.usable)||(dz&&!q.usable))continue;
                auto x=out.primal,z=out.dual;
                for(std::size_t i=0;i<n;++i){
                    if(px)x[i]=std::fma(alpha,p.delta[i],x[i]);
                    if(dz)z[i]=std::fma(alpha,q.delta[i],z[i]);
                }
                if(!finite(x)||!finite(z)||(x==out.primal&&z==out.dual))continue;
                ++step.candidate_evaluations;++out.certificate_evaluations;
                auto cert=certify_csr_goal(a,b,c,x,z,w);
                if(cert.status!=GoalCertificateStatus::Certified)continue;
                const double lower=std::max(out.lower,cert.lower),upper=std::min(out.upper,cert.upper);
                if(upper<lower){conflict=true;break;}
                const double v=width(lower,upper);
                if(v<step.width_upper){
                    step.accepted=choice;step.accepted_scale=alpha;
                    step.width_upper=v;step.lower=lower;step.upper=upper;
                    best_cert=cert;best_x=std::move(x);best_z=std::move(z);
                }
            }
            if(conflict)break;
        }
        if(conflict){
            out.status=AdaptiveGoalStatus::CertificateConflict;
            out.enclosure_available=false;out.lower=out.upper=out.width_upper=0;
            return out;
        }
        out.steps.push_back(step);
        if(step.accepted==GoalCorrection::None){
            out.status=out.inner_iterations>=o.total_iteration_budget?AdaptiveGoalStatus::IterationBudget:
                ((!p.usable&&!q.usable)?AdaptiveGoalStatus::InnerBreakdown:AdaptiveGoalStatus::Stagnation);
            return out;
        }
        out.primal=std::move(best_x);out.dual=std::move(best_z);out.last_certificate=best_cert;
        out.lower=step.lower;out.upper=step.upper;out.width_upper=step.width_upper;
        if(met()){out.status=AdaptiveGoalStatus::GoalMet;return out;}
    }
    out.status=out.inner_iterations>=o.total_iteration_budget?AdaptiveGoalStatus::IterationBudget:AdaptiveGoalStatus::RoundLimit;
    return out;
}
}
