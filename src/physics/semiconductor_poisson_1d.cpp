#include "toxal/physics/semiconductor_poisson_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <span>
#include <utility>
#include <vector>

namespace toxal::physics {
namespace {
constexpr long double elementary_charge=1.602176634e-19L;
constexpr long double boltzmann=1.380649e-23L;
constexpr long double epsilon0=8.8541878128e-12L;
constexpr double thermal_potential_limit=80.;
void positive(double x){if(!std::isfinite(x)||x<=0.)throw std::invalid_argument("expected finite positive semiconductor input");}
double checked(long double x){
    const double v=static_cast<double>(x);
    if(!std::isfinite(v))throw std::overflow_error("semiconductor numeric range exceeded");
    return v;
}
void admissible(double x){
    if(!std::isfinite(x)||std::abs(x)>thermal_potential_limit)
        throw std::invalid_argument("semiconductor thermal potential exceeds supported +/-80 range");
}

// Row-equilibrated residual, fixed positive row scales preserve Newton's
// direction and prevent arbitrary SI units from triggering early convergence.
double residual(const std::vector<double>& u,const std::vector<double>& d,
        const std::vector<double>& scale,double gamma,std::vector<double>& r){
    double maxnorm=0.;
    for(std::size_t i=1;i+1<u.size();i++){
        const double a=gamma/scale[i];
        const double v=a*((u[i]-u[i-1])+(u[i]-u[i+1]))+
            std::sinh(u[i])/scale[i]-d[i]/scale[i];
        if(!std::isfinite(v))throw std::overflow_error("nonfinite semiconductor residual");
        r[i-1]=v;maxnorm=std::max(maxnorm,std::abs(v));
    }
    return maxnorm;
}

std::vector<double> newton_step(const std::vector<double>& u,
        const std::vector<double>& scale,double gamma,const std::vector<double>& r){
    const std::size_t n=r.size();
    std::vector<double> c(n),z(n);
    for(std::size_t j=0;j<n;j++){
        const std::size_t i=j+1;
        const double a=gamma/scale[i];
        const double diagonal=2.*a+std::cosh(u[i])/scale[i];
        const double pivot=j==0?diagonal:diagonal+a*c[j-1];
        if(!std::isfinite(pivot)||pivot<=0.)throw std::runtime_error("semiconductor tridiagonal factorization failed");
        c[j]=j+1<n?-a/pivot:0.;
        z[j]=(-r[j]+(j==0?0.:a*z[j-1]))/pivot;
        if(!std::isfinite(z[j]))throw std::runtime_error("nonfinite semiconductor Newton step");
    }
    for(std::size_t j=n-1;j>0;j--)z[j-1]-=c[j-1]*z[j];
    return z;
}
struct Prepared {
    long double vt{},ld{},ni{};
    double dx{},gamma{},lo{},hi{};
    std::vector<double> u,d,scale;
};
Prepared prepare(const SemiconductorPoisson1DProblem& p,const SemiconductorPoisson1DOptions& o){
    positive(p.length_m);positive(p.relative_permittivity);positive(p.temperature_K);
    positive(p.intrinsic_density_per_m3);
    if(p.net_doping_per_m3.size()<3||p.net_doping_per_m3.size()>1000001)
        throw std::invalid_argument("semiconductor mesh requires 3 to 1000001 supplied doping nodes");
    if(o.max_iterations==0||o.max_iterations>10000||o.max_backtracks==0||o.max_backtracks>1024||
       !std::isfinite(o.relative_tolerance)||o.relative_tolerance<=0.||o.relative_tolerance>=1.)
        throw std::invalid_argument("invalid semiconductor Newton options");
    const std::size_t n=p.net_doping_per_m3.size();
    const long double vt=boltzmann*p.temperature_K/elementary_charge;
    const long double eps=epsilon0*p.relative_permittivity;
    const long double ni=p.intrinsic_density_per_m3;
    const long double ld=std::sqrt(eps*vt/(2.L*elementary_charge*ni));
    const double dx=p.length_m/static_cast<double>(n-1);
    positive(dx);
    const long double ratio=ld/dx;
    const double gamma=checked(ratio*ratio);
    positive(gamma);

    std::vector<double> u(n),d(n),scale(n);
    for(std::size_t i=0;i<n;i++){
        if(!std::isfinite(p.net_doping_per_m3[i]))
            throw std::invalid_argument("nonfinite semiconductor doping");
        d[i]=checked(static_cast<long double>(p.net_doping_per_m3[i])/(2.L*ni));
        u[i]=std::asinh(d[i]);admissible(u[i]);
        scale[i]=std::max({1.,gamma,std::abs(d[i])});
    }
    const auto [mn,mx]=std::minmax_element(u.begin(),u.end());
    double lo=*mn,hi=*mx;
    const auto boundary=[&](const std::optional<double>& potential,double neutral){
        if(!potential)return neutral;
        if(!std::isfinite(*potential))throw std::invalid_argument("nonfinite semiconductor boundary potential");
        const double x=checked(static_cast<long double>(*potential)/vt);
        admissible(x);return x;
    };
    u.front()=boundary(p.left_potential_V,u.front());
    u.back()=boundary(p.right_potential_V,u.back());
    lo=std::min({lo,u.front(),u.back()});hi=std::max({hi,u.front(),u.back()});

    return {vt,ld,ni,dx,gamma,lo,hi,std::move(u),std::move(d),std::move(scale)};
}
SemiconductorPoisson1DResult solve_impl(
    const SemiconductorPoisson1DProblem& p,const SemiconductorPoisson1DOptions& o,
    std::span<const double> warm_start_V = {}){
    auto prepared=prepare(p,o);
    auto& u=prepared.u;const auto& d=prepared.d;const auto& scale=prepared.scale;
    const auto n=u.size();const auto vt=prepared.vt,ld=prepared.ld,ni=prepared.ni;
    const auto dx=prepared.dx,gamma=prepared.gamma,lo=prepared.lo,hi=prepared.hi;
    if(!warm_start_V.empty()){
        if(warm_start_V.size()!=n)throw std::invalid_argument("invalid semiconductor warm-start field length");
        // Use exact new stage boundary values; clamp interior warm start into
        // the new maximum-principle interval before forming its first residual.
        for(std::size_t i=1;i+1<n;++i){
            const auto v=checked(static_cast<long double>(warm_start_V[i])/vt);
            u[i]=std::clamp(v,lo,hi);
        }
    }

    SemiconductorPoisson1DResult result;
    result.thermal_voltage_V=checked(vt);positive(result.thermal_voltage_V);
    result.intrinsic_debye_length_m=checked(ld);positive(result.intrinsic_debye_length_m);
    std::vector<double> r(n-2),trial_r(n-2),trial=u;
    double norm=residual(u,d,scale,gamma,r);
    for(std::size_t iter=0;iter<o.max_iterations&&norm>o.relative_tolerance;iter++){
        auto step=newton_step(u,scale,gamma,r);
        double alpha=1.;bool accepted=false;
        for(std::size_t bt=0;bt<=o.max_backtracks;bt++){
            for(std::size_t i=1;i+1<n;i++)
                trial[i]=std::clamp(u[i]+alpha*step[i-1],lo,hi);
            const double trialnorm=residual(trial,d,scale,gamma,trial_r);
            // Scaled residual Armijo sufficient decrease, with exact
            // convergence accepted even if the last step reaches roundoff.
            if(trialnorm<=o.relative_tolerance||
                trialnorm<norm*(1.-1e-4*alpha)){
                u.swap(trial);r.swap(trial_r);norm=trialnorm;
                accepted=true;++result.newton_iterations;break;
            }
            alpha*=.5;++result.line_search_backtracks;
        }
        if(!accepted)break;
    }
    result.normalized_residual=norm;
    result.converged=norm<=o.relative_tolerance;
    result.coordinates_m.reserve(n);result.potential_V.reserve(n);
    result.electron_density_per_m3.reserve(n);result.hole_density_per_m3.reserve(n);
    result.charge_C_per_m3.reserve(n);result.face_electric_field_V_per_m.reserve(n-1);
    for(std::size_t i=0;i<n;i++){
        result.coordinates_m.push_back(i+1==n?p.length_m:dx*static_cast<double>(i));
        result.potential_V.push_back(checked(vt*u[i]));
        result.electron_density_per_m3.push_back(checked(ni*std::exp(static_cast<long double>(u[i]))));
        result.hole_density_per_m3.push_back(checked(ni*std::exp(-static_cast<long double>(u[i]))));
        if(result.electron_density_per_m3.back()<=0.||result.hole_density_per_m3.back()<=0.)
            throw std::overflow_error("semiconductor carrier density underflows positive range");
        result.charge_C_per_m3.push_back(checked(elementary_charge*(
            static_cast<long double>(p.net_doping_per_m3[i])-2.L*ni*std::sinh(static_cast<long double>(u[i])))));
        if(i)result.face_electric_field_V_per_m.push_back(checked(-vt*(u[i]-u[i-1])/dx));
    }
    return result;
}
} // namespace
SemiconductorPoisson1DResult solve_semiconductor_poisson_1d(
    const SemiconductorPoisson1DProblem& p,const SemiconductorPoisson1DOptions& o){
    return solve_impl(p,o);
}

SemiconductorPoissonContinuation1DResult solve_semiconductor_poisson_continuation_1d(
    const SemiconductorPoisson1DProblem& p,const SemiconductorPoissonContinuation1DOptions& o){
    const auto finite=[](double x){return std::isfinite(x);};
    if(!finite(o.initial_fraction_step)||!finite(o.minimum_fraction_step)||
       !finite(o.step_growth)||o.minimum_fraction_step<=0||
       o.initial_fraction_step<o.minimum_fraction_step||o.initial_fraction_step>1||
       o.step_growth<=1||o.step_growth>4||o.max_stage_attempts==0||
       o.max_stage_attempts>10000||o.max_total_newton_iterations==0||
       o.max_total_newton_iterations>1000000)
        throw std::invalid_argument("invalid semiconductor continuation options");
    // Validate the original target, not merely its easily accepted zero stage.
    const auto prepared=prepare(p,o.stage_newton);
    auto stage=p;
    const auto set_stage=[&](double f){
        if(f==1){stage=p;return;}
        for(std::size_t i=0;i<prepared.d.size();++i){
            // Neutral potentials change linearly with homotopy fraction even
            // when concentration spans many orders. Keep exact full target
            // samples at f=1 rather than reconstructing their rounded values.
            stage.net_doping_per_m3[i]=checked(2.L*prepared.ni*
                std::sinh(static_cast<long double>(f)*std::asinh(static_cast<long double>(prepared.d[i]))));
        }
        if(p.left_potential_V)stage.left_potential_V=f*(*p.left_potential_V);
        if(p.right_potential_V)stage.right_potential_V=f*(*p.right_potential_V);
    };
    SemiconductorPoissonContinuation1DResult result;
    set_stage(0);
    result.last_accepted_solution=solve_impl(stage,o.stage_newton);
    if(!result.last_accepted_solution.converged)
        throw std::runtime_error("zero semiconductor continuation stage did not converge");
    double step=o.initial_fraction_step;
    for(std::size_t attempt=0;attempt<o.max_stage_attempts;++attempt){
        const auto remaining_iterations=o.max_total_newton_iterations-result.total_newton_iterations;
        if(remaining_iterations==0){
            result.stop_reason=SemiconductorContinuationStopReason1D::NewtonBudgetExhausted;break;
        }
        const double remaining_fraction=1.-result.reached_fraction;
        const double next=step>=remaining_fraction?1.:result.reached_fraction+step;
        if(!(next>result.reached_fraction)){
            result.stop_reason=SemiconductorContinuationStopReason1D::FractionStagnation;break;
        }
        set_stage(next);
        auto options=o.stage_newton;
        options.max_iterations=std::min(options.max_iterations,remaining_iterations);
        auto trial=solve_impl(stage,options,result.last_accepted_solution.potential_V);
        result.total_newton_iterations+=trial.newton_iterations;
        result.total_line_search_backtracks+=trial.line_search_backtracks;
        result.stages.push_back({next,trial.converged,trial.newton_iterations,
                                  trial.line_search_backtracks,trial.normalized_residual});
        if(trial.converged){
            result.last_accepted_solution=std::move(trial);
            result.reached_fraction=next;
            if(next==1.){
                result.converged=true;result.stop_reason=SemiconductorContinuationStopReason1D::TargetSatisfied;break;
            }
            step=std::min(1.-next,step*o.step_growth);
        }else{
            const double half=step*.5;
            if(half<o.minimum_fraction_step){
                result.stop_reason=SemiconductorContinuationStopReason1D::MinimumStepReached;break;
            }
            step=half;
        }
    }
    return result;
}
} // namespace toxal::physics
