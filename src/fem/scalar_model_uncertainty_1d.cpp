#include "toxal/fem/scalar_model_uncertainty_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
namespace toxal::fem {
namespace {
using LD=long double;
struct Conditional {LD w{}, wy{};};
double mean_field(const std::vector<double>& x) {
    LD sum=(static_cast<LD>(x.front())+x.back())/2;
    for (std::size_t i=1;i+1<x.size();++i) sum+=x[i];
    const double val=static_cast<double>(sum/(x.size()-1));
    if (!std::isfinite(val)) throw std::overflow_error("nonfinite scalar field mean");
    return val;
}
bool solve_state(const ScalarModelScenario1D& s, std::size_t n,
                 const linalg::SolverOptions& linear_options,
                 const nonlinear::NewtonOptions& nonlinear_options,
                 ScalarModelState1D& r) {
    auto source=[a=s.amplitude](double x){return a*std::sin(std::numbers::pi_v<double>*x);};
    if (s.weight==0) return true;
    if (s.nonlinear_probability<1) {
        r.linear_evaluated=true;
        auto v=solve_poisson_1d({1,n,1,source,0,s.boundary},linear_options);
        r.linear_residual=v.linear_solver.residual_norm;
        r.linear_iterations=v.linear_solver.iterations;
        if (!v.linear_solver.converged || !std::isfinite(r.linear_residual)) return false;
        r.linear_mean=mean_field(v.values);
    }
    if (s.nonlinear_probability>0) {
        r.nonlinear_evaluated=true;
        auto v=solve_nonlinear_diffusion_1d({1,n,source,0,s.boundary},{},nonlinear_options);
        r.nonlinear_residual=v.nonlinear_solver.residual_norm;
        r.nonlinear_iterations=v.nonlinear_solver.iterations;
        if (!v.nonlinear_solver.converged || !std::isfinite(r.nonlinear_residual)) return false;
        r.nonlinear_mean=mean_field(v.nonlinear_solver.solution);
    }
    return true;
}
ScalarModelMoments1D moments(std::span<const ScalarModelScenario1D> ss,
    const std::vector<ScalarModelState1D>& rr,LD total) {
    LD mean=0, within=0, between=0;
    std::map<double,Conditional> amplitude,boundary;
    std::vector<LD> conditional(ss.size());
    for(std::size_t i=0;i<ss.size();++i) {
        const auto& s=ss[i]; const auto& r=rr[i]; if(s.weight==0) continue;
        LD w=s.weight/total,p=s.nonlinear_probability,l=r.linear_mean,v=r.nonlinear_mean;
        LD m=(1-p)*l+p*v;
        conditional[i]=m; mean+=w*m;
        within+=w*p*(1-p)*(l-v)*(l-v);
        amplitude[s.amplitude].w+=w; amplitude[s.amplitude].wy+=w*m;
        boundary[s.boundary].w+=w; boundary[s.boundary].wy+=w*m;
    }
    for(std::size_t i=0;i<ss.size();++i) {
        LD d=conditional[i]-mean;
        between+=ss[i].weight/total*d*d;
    }
    auto marginal=[mean](const auto& groups){
        LD var=0; for(const auto& [key,c]:groups){(void)key;LD d=c.wy/c.w-mean;var+=c.w*d*d;}return var;
    };
    LD a=marginal(amplitude), b=marginal(boundary);
    LD sa=std::clamp((a+between-b)/2,LD(0),between),sb=between-sa;
    ScalarModelMoments1D m{static_cast<double>(mean),static_cast<double>(within+between),
        static_cast<double>(within),static_cast<double>(between),static_cast<double>(sa),static_cast<double>(sb)};
    if (!std::isfinite(m.mean)||!std::isfinite(m.total_variance))
        throw std::overflow_error("scalar model moments exceed finite range");
    return m;
}
}
ScalarModelUncertainty1D solve_scalar_model_uncertainty_1d(
    std::span<const ScalarModelScenario1D> scenarios,std::size_t elements,
    const linalg::SolverOptions& lo,const nonlinear::NewtonOptions& no) {
    if(scenarios.empty()||elements<2||elements>(std::numeric_limits<std::size_t>::max()-1)/2)
        throw std::invalid_argument("invalid scenario count or mesh");
    std::set<std::pair<double,double>> pairs;
    LD total=0;
    for(const auto& s:scenarios) {
        if(!std::isfinite(s.amplitude)||!std::isfinite(s.boundary)||!std::isfinite(s.weight)||
           !std::isfinite(s.nonlinear_probability)||s.weight<0||s.nonlinear_probability<0||
           s.nonlinear_probability>1||!pairs.emplace(s.amplitude,s.boundary).second)
            throw std::invalid_argument("invalid or duplicate scalar scenario");
        total+=s.weight;
    }
    if(!(total>0)||!std::isfinite(total)) throw std::invalid_argument("invalid total weight");
    ScalarModelUncertainty1D result;
    result.coarse_states.resize(scenarios.size()); result.fine_states.resize(scenarios.size());
    for(std::size_t i=0;i<scenarios.size();++i){
        if(!solve_state(scenarios[i],elements,lo,no,result.coarse_states[i])||
           !solve_state(scenarios[i],2*elements,lo,no,result.fine_states[i])) return result;
    }
    result.coarse=moments(scenarios,result.coarse_states,total);
    result.fine=moments(scenarios,result.fine_states,total);
    LD rms=0,maximum=0;
    for(std::size_t i=0;i<scenarios.size();++i){
        const auto& s=scenarios[i]; if(s.weight==0) continue;
        const auto& c=result.coarse_states[i];const auto& f=result.fine_states[i];
        LD p=s.nonlinear_probability,a=static_cast<LD>(f.linear_mean)-c.linear_mean,
           b=static_cast<LD>(f.nonlinear_mean)-c.nonlinear_mean;
        rms+=s.weight/total*((1-p)*a*a+p*b*b);
        if(p<1)maximum=std::max(maximum,std::abs(a));
        if(p>0)maximum=std::max(maximum,std::abs(b));
    }
    result.rms_mesh_change=static_cast<double>(std::sqrt(rms));
    result.maximum_mesh_change=static_cast<double>(maximum);
    result.signed_mean_mesh_change=result.fine.mean-result.coarse.mean;
    if(!std::isfinite(result.rms_mesh_change)||!std::isfinite(result.maximum_mesh_change)||
       !std::isfinite(result.signed_mean_mesh_change))throw std::overflow_error("nonfinite mesh change");
    result.complete=true;
    return result;
}
}
