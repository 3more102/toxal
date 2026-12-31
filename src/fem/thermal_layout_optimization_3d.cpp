#include "toxal/fem/thermal_layout_optimization_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace toxal::fem {
namespace {
constexpr long double feasibility_tolerance = 1e-12L;

long double volume_fraction(std::span<const double> x,std::span<const long double> weights) {
    long double sum=0;
    for(std::size_t i=0;i<x.size();++i)sum+=weights[i]*x[i];
    return sum;
}

void validate_design(std::span<const double> x,std::span<const long double> weights,double fraction) {
    if(x.size()!=weights.size()||
       !std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v)&&v>=0&&v<=1;})||
       std::abs(volume_fraction(x,weights)-fraction)>feasibility_tolerance)
        throw std::invalid_argument("Thermal layout density violates box or physical-volume constraints.");
}

// Projection in the volume-weighted Euclidean metric. The Lagrange
// multiplier is scalar: x_i = clip(y_i - lambda,0,1). Weighted mass is
// monotone in lambda, so deterministic bisection yields the feasible point
// without changing the physical volume weighting for unequal cells/groups.
std::vector<double> project(std::span<const long double> y,std::span<const long double> weights,double fraction) {
    std::vector<double> x(y.size(),fraction);
    if(fraction==0||fraction==1)return x;
    long double lo=std::numeric_limits<long double>::infinity();
    long double hi=-lo;
    for(auto v:y){lo=std::min(lo,v-1);hi=std::max(hi,v);}
    for(unsigned t=0;t<120;++t) {
        const long double mid=std::midpoint(lo,hi);
        long double sum=0;
        for(std::size_t i=0;i<y.size();++i)
            sum+=weights[i]*std::clamp(y[i]-mid,0.0L,1.0L);
        if(sum>fraction)lo=mid;else hi=mid;
    }
    const auto lambda=std::midpoint(lo,hi);
    for(std::size_t i=0;i<y.size();++i)x[i]=static_cast<double>(std::clamp(y[i]-lambda,0.0L,1.0L));
    validate_design(x,weights,fraction);
    return x;
}

std::vector<long double> group_gradient(
    const ScalarDiffusionSensitivity3DResult& r,std::span<const std::size_t> groups,
    std::size_t count,long double delta
) {
    std::vector<long double> gradient(count);
    for(std::size_t e=0;e<groups.size();++e)
        gradient[groups[e]]+=delta*r.d_objective_d_cell_diffusivity[e];
    for(auto v:gradient)if(!std::isfinite(v))
        throw std::overflow_error("Thermal layout derivative exceeds the finite range.");
    return gradient;
}

std::vector<long double> normalized_direction(
    std::span<const long double> gradient,std::span<const long double> weights,
    long double& reference_scale
) {
    std::vector<long double> direction(gradient.size());
    long double scale=0;
    // A uniform shift in the volume-metric gradient is normal to the
    // equality constraint. Remove it before scaling so a large constant
    // component cannot hide useful feasible-direction differences.
    const long double mean=std::accumulate(gradient.begin(),gradient.end(),0.0L)/
        std::accumulate(weights.begin(),weights.end(),0.0L);
    for(std::size_t i=0;i<gradient.size();++i) {
        direction[i]=gradient[i]/weights[i]-mean;
        if(!std::isfinite(direction[i]))
            throw std::overflow_error("Thermal layout metric derivative exceeds the finite range.");
        scale=std::max(scale,std::abs(direction[i]));
    }
    if(reference_scale==0)reference_scale=scale>0?scale:1.0L;
    // Preserve the initial scale as a floor: repeatedly normalizing a
    // vanishing derivative to unit size would make the stopping metric
    // meaningless near an interior stationary point.
    scale=std::max(scale,reference_scale);
    for(auto& v:direction)v/=scale;
    return direction;
}

std::vector<double> projected_step(
    std::span<const double>x,std::span<const long double>direction,
    std::span<const long double>weights,double step,double fraction
) {
    std::vector<long double> y(x.size());
    for(std::size_t i=0;i<x.size();++i)y[i]=x[i]-static_cast<long double>(step)*direction[i];
    return project(y,weights,fraction);
}

double max_difference(std::span<const double>a,std::span<const double>b) {
    double result=0;
    for(std::size_t i=0;i<a.size();++i)result=std::max(result,std::abs(a[i]-b[i]));
    return result;
}
}

ThermalLayoutOptimizationResult3D optimize_thermal_layout_3d(
    const ScalarDiffusion3DProblem& input,std::span<const double> objective_weights,
    const ThermalLayoutOptimizationOptions3D& o,const linalg::SolverOptions& solver_options
) {
    if(input.diffusivity||input.diffusivity_tensor||!input.cell_diffusivity.empty()||
       !input.cell_diffusivity_tensors.empty())
        throw std::invalid_argument("Thermal layout optimization supplies the material; input material must be empty.");
    if(!std::isfinite(o.low_conductivity)||!std::isfinite(o.high_conductivity)||
       !(o.low_conductivity>0&&o.high_conductivity>o.low_conductivity)||
       !std::isfinite(o.material_volume_fraction)||o.material_volume_fraction<0||o.material_volume_fraction>1||
       o.max_iterations==0||o.max_iterations>10000||o.max_line_search_trials==0||o.max_line_search_trials>64||
       !(o.initial_step>0&&o.initial_step<=1e6)||!(o.armijo_fraction>0&&o.armijo_fraction<1)||
       !(o.projected_tolerance>0&&o.projected_tolerance<=1))
        throw std::invalid_argument("Invalid thermal layout optimization controls.");

    input.mesh.validate();
    const auto cells=input.mesh.elements.size();
    std::vector<std::size_t> groups=o.cell_groups;
    if(groups.empty()){groups.resize(cells);std::iota(groups.begin(),groups.end(),std::size_t{0});}
    if(cells==0||groups.size()!=cells||
       std::any_of(groups.begin(),groups.end(),[&](std::size_t i){return i>=cells;}))
        throw std::invalid_argument("Thermal layout needs one valid group index per cell.");
    const auto count=*std::max_element(groups.begin(),groups.end())+1;
    std::vector<long double> weights(count,0);
    long double total=0;
    for(std::size_t e=0;e<cells;++e){
        const auto geom=evaluate_tetrahedron_p1_physical_gradients_3d(input.mesh,e);
        const long double volume=std::abs(static_cast<long double>(geom.signed_jacobian_determinant))/6;
        weights[groups[e]]+=volume;total+=volume;
    }
    if(!(total>0)||!std::isfinite(total))
        throw std::invalid_argument("Thermal layout physical volume is not representable.");
    ThermalLayoutOptimizationResult3D out;
    for(auto& w:weights){
        w/=total;
        if(!(w>0)||!std::isfinite(w)||static_cast<double>(w)==0)
            throw std::invalid_argument("Thermal layout groups must be contiguous and have positive representable volume.");
        out.group_volume_weights.push_back(static_cast<double>(w));
    }
    auto x=o.initial_group_fractions;
    if(x.empty())x.assign(count,o.material_volume_fraction);
    validate_design(x,weights,o.material_volume_fraction);
    ScalarDiffusion3DProblem problem=input;
    problem.cell_diffusivity.resize(cells);
    const long double delta=static_cast<long double>(o.high_conductivity)-o.low_conductivity;
    auto evaluate=[&](std::span<const double> density){
        validate_design(density,weights,o.material_volume_fraction);
        for(std::size_t e=0;e<cells;++e)
            problem.cell_diffusivity[e]=std::lerp(o.low_conductivity,o.high_conductivity,density[groups[e]]);
        ++out.evaluations;
        return solve_scalar_diffusion_sensitivity_3d(problem,objective_weights,solver_options);
    };
    auto current=evaluate(x);
    auto record=[&](std::size_t iter,std::size_t back,double step,double objective,
                    std::span<const double> design,double norm,bool accepted){
        ThermalLayoutTrial3D item{iter,back,step,objective,
            static_cast<double>(volume_fraction(design,weights)),norm,accepted,{}};
        if(o.record_trial_designs)item.group_fractions.assign(design.begin(),design.end());
        out.trials.push_back(std::move(item));
    };
    record(0,0,0,current.objective,x,0,true);

    long double reference_scale=0;
    for(std::size_t iter=1;iter<=o.max_iterations;++iter) {
        const auto g=group_gradient(current,groups,count,delta);
        const auto direction=normalized_direction(g,weights,reference_scale);
        const auto probe=projected_step(x,direction,weights,1.,o.material_volume_fraction);
        out.projected_residual=max_difference(x,probe);
        if(out.projected_residual<=o.projected_tolerance) {
            out.stop_reason=ThermalLayoutStop3D::ProjectedStationary;break;
        }
        bool accepted=false;
        double step=o.initial_step;
        for(std::size_t back=0;back<o.max_line_search_trials;++back,step*=.5) {
            auto trial=projected_step(x,direction,weights,step,o.material_volume_fraction);
            const double norm=max_difference(x,trial);
            if(norm==0)break;
            long double decrease=0;
            for(std::size_t i=0;i<count;++i)decrease+=g[i]*(static_cast<long double>(trial[i])-x[i]);
            if(!(decrease<0))continue;
            auto candidate=evaluate(trial);
            const long double rhs=static_cast<long double>(current.objective)+o.armijo_fraction*decrease;
            accepted=candidate.objective<current.objective&&candidate.objective<=rhs;
            record(iter,back,step,candidate.objective,trial,norm,accepted);
            if(accepted){
                x=std::move(trial);current=std::move(candidate);++out.accepted_steps;break;
            }
        }
        if(!accepted){out.stop_reason=ThermalLayoutStop3D::LineSearchFailed;break;}
    }

    const auto final_gradient=group_gradient(current,groups,count,delta);
    const auto final_direction=normalized_direction(final_gradient,weights,reference_scale);
    out.projected_residual=max_difference(x,projected_step(x,final_direction,weights,1.,o.material_volume_fraction));
    if(out.projected_residual<=o.projected_tolerance)
        out.stop_reason=ThermalLayoutStop3D::ProjectedStationary;
    out.group_fractions=std::move(x);
    out.cell_fractions.reserve(cells);
    for(auto group:groups)out.cell_fractions.push_back(out.group_fractions[group]);
    out.sensitivity=std::move(current);
    return out;
}
}
