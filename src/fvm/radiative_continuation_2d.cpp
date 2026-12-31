#include "toxal/fvm/radiative_continuation_2d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fvm {
namespace {
bool finite_positive(double x){return std::isfinite(x)&&x>0;}
struct InterpolatedProblem {
    SteadyHeat2DProblem p;
    std::array<std::optional<ConvectionRadiationBoundary2D>,4> nonlinear;
};
double blend(double a,double b,double t){return t==0?a:t==1?b:std::lerp(a,b,t);}
InterpolatedProblem interpolate(const SteadyHeat2DProblem& spatial,const RadiativeContinuationLoad2D& a,
    const RadiativeContinuationLoad2D& b,double t){
    InterpolatedProblem q;q.p=spatial;const auto n=spatial.nx*spatial.ny;
    if(!a.source_W_m3.empty()||!b.source_W_m3.empty()){
        q.p.source_W_m3.resize(n);
        for(std::size_t i=0;i<n;++i)q.p.source_W_m3[i]=blend(a.source_W_m3.empty()?0:a.source_W_m3[i],
                                                          b.source_W_m3.empty()?0:b.source_W_m3[i],t);
    }
    for(std::size_t i=0;i<4;++i){
        if(a.nonlinear_sides[i]){
            const auto x=*a.nonlinear_sides[i],y=*b.nonlinear_sides[i];
            q.nonlinear[i]=ConvectionRadiationBoundary2D{blend(x.film_W_m2_K,y.film_W_m2_K,t),
                blend(x.emissivity,y.emissivity,t),blend(x.convection_ambient_K,y.convection_ambient_K,t),
                blend(x.radiation_ambient_K,y.radiation_ambient_K,t)};
            if(q.nonlinear[i]->film_W_m2_K==0&&q.nonlinear[i]->emissivity==0)
                throw std::overflow_error("Continuation interpolation lost a positive surface coefficient.");
        }else{
            const double v=blend(a.linear_boundary_values[i],b.linear_boundary_values[i],t);
            q.p.boundary[i].value=[v](double,double){return v;};
        }
    }
    return q;
}
std::size_t total_iterations(const RadiativeSteadyHeat2DResult& r){
    std::size_t n=0;for(auto a:r.history){
        if(a.linear_iterations>std::numeric_limits<std::size_t>::max()-n)throw std::overflow_error("Continuation linear iteration audit overflow.");
        n+=a.linear_iterations;
    }return n;
}
}
RadiativeContinuationResult2D continue_radiative_steady_heat_2d(const SteadyHeat2DProblem& spatial,
    const RadiativeContinuationLoad2D& a,const RadiativeContinuationLoad2D& b,
    std::span<const double> initial,const RadiativeContinuationOptions2D& o){
    if(!spatial.nx||!spatial.ny||spatial.nx>std::numeric_limits<std::size_t>::max()/spatial.ny||
       !spatial.source_W_m3.empty()||spatial.geometric_multigrid)
        throw std::invalid_argument("Continuation requires a fixed spatial-only thermal template.");
    const auto n=spatial.nx*spatial.ny;
    if(!finite_positive(o.minimum_step)||!finite_positive(o.initial_step)||!finite_positive(o.maximum_step)||
       !(o.minimum_step<=o.initial_step&&o.initial_step<=o.maximum_step&&o.maximum_step<=1)||
       !std::isfinite(o.growth_factor)||o.growth_factor<=1||o.growth_factor>4||
       !std::isfinite(o.shrink_factor)||o.shrink_factor<=0||o.shrink_factor>=1||
       !finite_positive(o.absolute_predictor_tolerance_K)||!std::isfinite(o.relative_predictor_tolerance)||
       o.relative_predictor_tolerance<0||o.relative_predictor_tolerance>=1||
       !o.maximum_native_attempts||o.maximum_native_attempts>10000||
       (o.retain_accepted_temperatures&&(!o.maximum_retained_temperature_values||
          n>o.maximum_retained_temperature_values/o.maximum_native_attempts)))
        throw std::invalid_argument("Invalid continuation step, attempt or retention controls.");
    const auto in_range=[&](double t){return std::isfinite(t)&&t>=o.corrector.minimum_temperature_K&&t<=o.corrector.maximum_temperature_K;};
    if(initial.size()!=n||!std::all_of(initial.begin(),initial.end(),in_range))
        throw std::invalid_argument("Invalid continuation initial temperature.");
    for(const auto* p:{&a,&b}){
        if((!p->source_W_m3.empty()&&p->source_W_m3.size()!=n)||
           !std::all_of(p->source_W_m3.begin(),p->source_W_m3.end(),[](double v){return std::isfinite(v);}))
            throw std::invalid_argument("Invalid continuation endpoint heat source.");
    }
    for(std::size_t i=0;i<4;++i){
        const auto& s=spatial.boundary[i];
        if(s.value||a.nonlinear_sides[i].has_value()!=b.nonlinear_sides[i].has_value())
            throw std::invalid_argument("Continuation requires fixed topology and no implicit template callbacks.");
        for(const auto* p:{&a,&b}){
            const auto v=p->linear_boundary_values[i];
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite continuation linear endpoint.");
            if(p->nonlinear_sides[i]){
                const auto x=*p->nonlinear_sides[i];
                if(s.kind!=HeatBoundaryKind::OutwardFlux||v!=0||!std::isfinite(x.film_W_m2_K)||x.film_W_m2_K<0||
                   !std::isfinite(x.emissivity)||x.emissivity<0||x.emissivity>1||(x.film_W_m2_K==0&&x.emissivity==0)||
                   !in_range(x.convection_ambient_K)||!in_range(x.radiation_ambient_K))
                    throw std::invalid_argument("Invalid continuation nonlinear endpoint.");
            }else if(s.kind!=HeatBoundaryKind::OutwardFlux&&!in_range(v))
                throw std::invalid_argument("Continuation prescribed temperature outside declared range.");
        }
    }
    RadiativeContinuationResult2D out;
    auto run=[&](double lambda,double step,std::span<const double> guess,RadiativeContinuationPredictor2D predictor,bool range_fallback){
        RadiativeSteadyHeat2DResult r;
        try{
            const auto p=interpolate(spatial,a,b,lambda);
            r=solve_radiative_steady_heat_2d(p.p,p.nonlinear,guess,o.corrector);
        }catch(const std::overflow_error& err){
            r.status=RadiativeSteadyHeat2DStatus::NumericalFailure;r.diagnostic=err.what();
        }
        RadiativeContinuationAttempt2D row;row.lambda=lambda;row.step=step;row.predictor=predictor;row.secant_out_of_range=range_fallback;
        row.solver_status=r.status;row.corrector_history_rows=r.history.size();row.linear_iterations=total_iterations(r);row.diagnostic=r.diagnostic;
        if(!r.history.empty()){
            row.last_cell_residual_W=r.history.back().max_cell_residual_W;
            row.last_residual_limit_W=r.history.back().residual_limit_W;
        }
        if(r.status==RadiativeSteadyHeat2DStatus::Converged){
            double defect=0,scale=0;
            if(predictor!=RadiativeContinuationPredictor2D::Initial){
                for(std::size_t i=0;i<n;++i){
                    defect=std::max(defect,std::abs(r.temperature_K[i]-guess[i]));
                    scale=std::max(scale,std::abs(guess[i]));
                }
                row.corrected_prediction_defect_K=defect;
                row.prediction_limit_K=std::max(o.absolute_predictor_tolerance_K,o.relative_predictor_tolerance*scale);
            }
            row.decision=row.corrected_prediction_defect_K&&defect>*row.prediction_limit_K?
                RadiativeContinuationDecision2D::PredictionDefectRejected:RadiativeContinuationDecision2D::Accepted;
        }
        out.attempts.push_back(std::move(row));return r;
    };
    std::vector<double> previous;double previous_lambda=0.;
    auto accept=[&](double lambda,RadiativeSteadyHeat2DResult r){
        RadiativeContinuationAccepted2D row;row.lambda=lambda;row.generated_heat_W=r.generated_heat_W;
        row.outward_heat_W=r.outward_heat_W;row.signed_balance_defect_W=r.signed_balance_defect_W;
        row.maximum_cell_residual_W=r.max_cell_balance_defect_W;row.cell_residual_limit_W=r.history.back().residual_limit_W;
        for(const auto& f:r.nonlinear_faces)row.maximum_surface_balance_defect_W=std::max(row.maximum_surface_balance_defect_W,std::abs(f.surface_balance_defect_W));
        if(o.retain_accepted_temperatures)row.temperature_K=r.temperature_K;
        if(out.last_accepted_lambda){previous_lambda=*out.last_accepted_lambda;previous=std::move(out.last_accepted_solution->temperature_K);}
        out.last_accepted_lambda=lambda;out.last_accepted_solution=std::move(r);out.accepted.push_back(std::move(row));
    };
    auto initial_result=run(0,0,initial,RadiativeContinuationPredictor2D::Initial,false);
    if(out.attempts.back().decision!=RadiativeContinuationDecision2D::Accepted)return out;
    accept(0,std::move(initial_result));
    double step=o.initial_step;
    while(*out.last_accepted_lambda<1){
        if(out.attempts.size()>=o.maximum_native_attempts){out.status=RadiativeContinuationStatus2D::AttemptBudget;return out;}
        const double current=*out.last_accepted_lambda,remaining=1-current;
        const double next=step>=remaining?1.:current+step;
        const double actual=next-current;
        if(!(actual>0)||next>1){out.status=RadiativeContinuationStatus2D::StepResolutionLimit;return out;}
        const auto& warm=out.last_accepted_solution->temperature_K;
        std::vector<double> guess=warm;auto predictor=RadiativeContinuationPredictor2D::Warm;bool range_fallback=false;
        if(o.use_secant_predictor&&!previous.empty()&&current>previous_lambda){
            const long double ratio=static_cast<long double>(actual)/(current-previous_lambda);
            bool valid=true;
            for(std::size_t i=0;i<n;++i){
                const long double x=static_cast<long double>(warm[i])+ratio*(static_cast<long double>(warm[i])-previous[i]);
                if(!std::isfinite(x)||x<o.corrector.minimum_temperature_K||x>o.corrector.maximum_temperature_K){valid=false;break;}
                guess[i]=static_cast<double>(x);
            }
            if(valid)predictor=RadiativeContinuationPredictor2D::Secant;
            else{guess=warm;range_fallback=true;}
        }
        auto trial=run(next,actual,guess,predictor,range_fallback);
        if(out.attempts.back().decision==RadiativeContinuationDecision2D::DirectFailure&&
           predictor==RadiativeContinuationPredictor2D::Secant&&o.retry_with_warm_start&&
           out.attempts.size()<o.maximum_native_attempts)
            trial=run(next,actual,warm,RadiativeContinuationPredictor2D::WarmFallback,false);
        const auto& row=out.attempts.back();
        if(row.decision==RadiativeContinuationDecision2D::Accepted){
            const bool grow=*row.corrected_prediction_defect_K<=.25*(*row.prediction_limit_K);
            accept(next,std::move(trial));
            if(next==1){out.status=RadiativeContinuationStatus2D::TargetReached;return out;}
            step=std::min(o.maximum_step,grow?std::max(step,actual)*o.growth_factor:step);
        }else{
            if(out.attempts.size()>=o.maximum_native_attempts){out.status=RadiativeContinuationStatus2D::AttemptBudget;return out;}
            if(step<=o.minimum_step||actual<=o.minimum_step){out.status=RadiativeContinuationStatus2D::StepResolutionLimit;return out;}
            double factor=o.shrink_factor;
            if(row.decision==RadiativeContinuationDecision2D::PredictionDefectRejected){
                const double ratio=*row.prediction_limit_K/(*row.corrected_prediction_defect_K);
                const bool secant=row.predictor==RadiativeContinuationPredictor2D::Secant;
                factor=std::clamp(.8*(secant?std::sqrt(ratio):ratio),std::min(o.shrink_factor,.8),.8);
            }
            step=std::max(o.minimum_step,actual*factor);
            if(current+step==current){out.status=RadiativeContinuationStatus2D::StepResolutionLimit;return out;}
        }
    }
    return out;
}

} // namespace toxal::fvm
