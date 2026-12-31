#include "toxal/fem/thermal_conductivity_inverse_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace toxal::fem {
namespace {
double checked(long double x){
    if(!std::isfinite(x)||std::abs(x)>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("Thermal inverse objective or derivative is not representable.");
    return static_cast<double>(x);
}
struct Problem {
    std::span<const ThermalInverseExperiment3D> e;
    const ThermalConductivityInverseOptions3D& o;
    const linalg::SolverOptions& solver;
    std::vector<double> ranges;
    Problem(std::span<const ThermalInverseExperiment3D> experiments,
            const ThermalConductivityInverseOptions3D& options,
            const linalg::SolverOptions& solver_options):e(experiments),o(options),solver(solver_options){
        if(e.empty()||o.lower.empty()||o.upper.size()!=o.lower.size()||
           o.prior.size()!=o.lower.size()||
           (!o.initial.empty()&&o.initial.size()!=o.lower.size())||
           !std::isfinite(o.regularization)||o.regularization<0||
           o.max_iterations==0||o.max_line_search_trials==0||o.max_line_search_trials>100||
           !std::isfinite(o.projected_tolerance)||!(o.projected_tolerance>0))
            throw std::invalid_argument("Thermal inverse requires complete bounded parameters and experiment data.");
        for(std::size_t i=0;i<o.lower.size();++i){
            const auto lo=o.lower[i],hi=o.upper[i],p=o.prior[i];
            if(!std::isfinite(lo)||!std::isfinite(hi)||!(lo>0)||!(hi>lo)||
               !std::isfinite(p)||p<lo||p>hi||
               (!o.initial.empty()&&(!std::isfinite(o.initial[i])||o.initial[i]<lo||o.initial[i]>hi)))
                throw std::invalid_argument("Thermal inverse conductivity bounds/initial/prior invalid.");
            ranges.push_back(hi-lo);
        }
        const auto& mesh=e.front().model.mesh;
        if(o.cell_groups.size()!=mesh.elements.size()||mesh.elements.empty())
            throw std::invalid_argument("Thermal inverse requires one group per tetrahedron.");
        std::vector<bool> present(o.lower.size(),false);
        for(auto g:o.cell_groups){
            if(g>=present.size())throw std::invalid_argument("Thermal inverse group label out of range.");
            present[g]=true;
        }
        if(std::find(present.begin(),present.end(),false)!=present.end())
            throw std::invalid_argument("Thermal inverse group labels must cover every parameter.");
        for(const auto& state:e){
            const auto& m=state.model;
            if(m.mesh.elements!=mesh.elements||m.mesh.nodes.size()!=mesh.nodes.size()||
               m.diffusivity||m.diffusivity_tensor||!m.cell_diffusivity.empty()||
               !m.cell_diffusivity_tensors.empty()||state.observations.empty())
                throw std::invalid_argument("Thermal inverse requires identical mesh, empty material assignment and observations.");
            for(std::size_t i=0;i<mesh.nodes.size();++i)
                if(m.mesh.nodes[i].x!=mesh.nodes[i].x||m.mesh.nodes[i].y!=mesh.nodes[i].y||
                   m.mesh.nodes[i].z!=mesh.nodes[i].z)
                    throw std::invalid_argument("Thermal inverse requires identical mesh coordinates.");
            std::set<std::size_t> seen;
            for(const auto& v:state.observations){
                if(v.node>=mesh.nodes.size()||!seen.insert(v.node).second||
                   !std::isfinite(v.measured_value)||!std::isfinite(v.weight)||!(v.weight>0))
                    throw std::invalid_argument("Thermal inverse observation invalid or duplicate node.");
            }
        }
    }
    void validate_k(std::span<const double> k)const{
        if(k.size()!=ranges.size())throw std::invalid_argument("Thermal inverse group conductivity size mismatch.");
        for(std::size_t i=0;i<k.size();++i)if(!std::isfinite(k[i])||k[i]<o.lower[i]||k[i]>o.upper[i])
            throw std::invalid_argument("Thermal inverse group conductivity outside bounds.");
    }
    ScalarDiffusion3DProblem model(std::size_t s,std::span<const double> k)const{
        auto m=e[s].model;m.require_anchored_components=true;
        m.cell_diffusivity.reserve(o.cell_groups.size());
        for(auto group:o.cell_groups)m.cell_diffusivity.push_back(k[group]);return m;
    }
    ThermalConductivityEvaluation3D forward(std::span<const double> k)const{
        validate_k(k);ThermalConductivityEvaluation3D r;
        long double data=0,reg=0;
        for(std::size_t s=0;s<e.size();++s){
            auto a=solve_scalar_diffusion_3d(model(s,k),solver);++r.direct_solves;
            if(!a.linear_solver.converged)throw std::runtime_error("Thermal inverse forward solve did not converge.");
            std::vector<double> predicted;
            for(auto v:e[s].observations){
                auto u=a.values[v.node];predicted.push_back(u);
                const long double residual=static_cast<long double>(u)-v.measured_value;
                data+=.5L*v.weight*residual*residual;
            }
            r.predicted_observations.push_back(std::move(predicted));
        }
        for(std::size_t g=0;g<k.size();++g){
            const long double z=(static_cast<long double>(k[g])-o.prior[g])/ranges[g];
            reg+=.5L*o.regularization*z*z;
        }
        r.data_misfit=checked(data);r.regularization=checked(reg);r.objective=checked(data+reg);
        return r;
    }
    void gradient(std::span<const double> k,ThermalConductivityEvaluation3D& r)const{
        std::vector<long double> derivative(k.size());
        for(std::size_t s=0;s<e.size();++s){
            const auto m=model(s,k);std::vector<double>w(m.mesh.nodes.size(),0.);
            const auto& obs=e[s].observations;const auto& predicted=r.predicted_observations[s];
            for(std::size_t j=0;j<obs.size();++j)
                w[obs[j].node]=checked(static_cast<long double>(obs[j].weight)*
                                      (static_cast<long double>(predicted[j])-obs[j].measured_value));
            const auto a=solve_scalar_diffusion_sensitivity_3d(m,w,solver);++r.sensitivity_calls;
            // Existing adjoint path uses full identity-row primal while
            // direct uses reduced free DOFs. Verify observation consistency
            // instead of silently using an unrelated primal field.
            for(std::size_t j=0;j<obs.size();++j){
                const auto u=a.forward.values[obs[j].node];
                const auto scale=std::max({1.,std::abs(u),std::abs(predicted[j])});
                if(std::abs(u-predicted[j])>1e-8*scale)
                    throw std::runtime_error("Thermal inverse primal/adjoint-forward observation mismatch.");
            }
            for(std::size_t c=0;c<o.cell_groups.size();++c)
                derivative[o.cell_groups[c]]+=a.d_objective_d_cell_diffusivity[c];
        }
        r.gradient.resize(k.size());
        for(std::size_t g=0;g<k.size();++g){
            derivative[g]+=static_cast<long double>(o.regularization)*
                ((static_cast<long double>(k[g])-o.prior[g])/ranges[g])/ranges[g];
            r.gradient[g]=checked(derivative[g]);
        }
    }
    std::vector<double> physical(std::span<const double> z)const{
        std::vector<double> k(z.size());for(std::size_t i=0;i<z.size();++i)
            k[i]=std::lerp(o.lower[i],o.upper[i],z[i]);
        return k;
    }
    std::vector<double> scaled_gradient(const ThermalConductivityEvaluation3D& r)const{
        std::vector<double> g(r.gradient.size());
        for(std::size_t i=0;i<g.size();++i)g[i]=checked(static_cast<long double>(r.gradient[i])*ranges[i]);
        return g;
    }
};
double norm_inf(std::span<const double> v){double n=0;for(auto x:v)n=std::max(n,std::abs(x));return n;}
double projected(std::span<const double> z,std::span<const double> g){
    double n=0;for(std::size_t i=0;i<z.size();++i)n=std::max(n,std::abs(z[i]-std::clamp(z[i]-g[i],0.,1.)));return n;
}
} // namespace

ThermalConductivityEvaluation3D evaluate_thermal_conductivity_observations_3d(
    std::span<const ThermalInverseExperiment3D> experiments,std::span<const double> k,
    const ThermalConductivityInverseOptions3D& inverse,const linalg::SolverOptions& solver_options){
    Problem p(experiments,inverse,solver_options);auto r=p.forward(k);p.gradient(k,r);return r;
}
ThermalConductivityInverseResult3D fit_thermal_conductivity_3d(
    std::span<const ThermalInverseExperiment3D> experiments,const ThermalConductivityInverseOptions3D& inverse,
    const linalg::SolverOptions& solver_options){
    Problem p(experiments,inverse,solver_options);ThermalConductivityInverseResult3D result;
    auto k=inverse.initial.empty()?inverse.prior:inverse.initial;
    std::vector<double> z(k.size());
    for(std::size_t i=0;i<z.size();++i)z[i]=(k[i]-inverse.lower[i])/p.ranges[i];
    auto current=p.forward(k);p.gradient(k,current);
    result.direct_solves+=current.direct_solves;result.sensitivity_calls+=current.sensitivity_calls;
    auto g=p.scaled_gradient(current);
    result.trials.push_back({0,0,0,current.objective,current.data_misfit,current.regularization,true,k});
    double step=std::clamp(1./std::max(norm_inf(g),1e-12),1e-10,1e10);
    for(std::size_t iteration=1;iteration<=inverse.max_iterations;++iteration){
        result.projected_residual=projected(z,g);
        if(result.projected_residual<=inverse.projected_tolerance){
            result.stop_reason=ThermalInverseStop3D::ProjectedStationary;break;
        }
        bool accepted=false;
        for(std::size_t trial=0;trial<inverse.max_line_search_trials;++trial){
            auto candidate=z;long double descent=0;
            for(std::size_t i=0;i<z.size();++i){
                candidate[i]=static_cast<double>(std::clamp(static_cast<long double>(z[i])-
                    static_cast<long double>(step)*g[i],0.L,1.L));
                descent+=static_cast<long double>(g[i])*(candidate[i]-z[i]);
            }
            if(!(descent<0)){step*=.5;continue;}
            auto nextk=p.physical(candidate);auto next=p.forward(nextk);
            result.direct_solves+=next.direct_solves;
            const bool take=next.objective<current.objective&&
                static_cast<long double>(next.objective)<=static_cast<long double>(current.objective)+1e-4L*descent;
            result.trials.push_back({iteration,trial,step,next.objective,next.data_misfit,next.regularization,take,nextk});
            if(!take){step*=.5;continue;}
            p.gradient(nextk,next);result.sensitivity_calls+=next.sensitivity_calls;
            auto ng=p.scaled_gradient(next);
            // Positive BB1 secant estimate, bounded to avoid unbounded
            // trial steps. Armijo still certifies every accepted decrease.
            long double ss=0,sy=0;
            for(std::size_t i=0;i<z.size();++i){
                const long double d=static_cast<long double>(candidate[i])-z[i];
                ss+=d*d;sy+=d*(static_cast<long double>(ng[i])-g[i]);
            }
            if(sy>0&&std::isfinite(ss/sy))step=static_cast<double>(std::clamp(ss/sy,1e-10L,1e10L));
            else step=std::min(step*2,1e10);
            z=std::move(candidate);k=std::move(nextk);g=std::move(ng);current=std::move(next);
            ++result.accepted_steps;accepted=true;break;
        }
        if(!accepted){result.stop_reason=ThermalInverseStop3D::LineSearchFailed;break;}
    }
    result.projected_residual=projected(z,g);
    if(result.projected_residual<=inverse.projected_tolerance)
        result.stop_reason=ThermalInverseStop3D::ProjectedStationary;
    result.group_conductivity=std::move(k);result.evaluation=std::move(current);
    return result;
}
} // namespace toxal::fem
