#include "toxal/physics/scalar_cavity_layout_2d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace toxal::optics {
namespace {
constexpr long double feasibility=1e-12L;
double checked(long double x){
    if(!std::isfinite(x)||std::abs(x)>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("Scalar cavity layout exceeds numeric range.");
    return static_cast<double>(x);
}
struct Problem {
    const fem::TriangleMesh2D& mesh;
    const ScalarCavityLayoutOptions2D& o;
    linalg::SparseSymmetricEigenOptions eigen;
    std::vector<std::size_t> groups;
    std::vector<long double> area,weights;
    Problem(const fem::TriangleMesh2D& m,const ScalarCavityLayoutOptions2D& layout,
            const linalg::SparseSymmetricEigenOptions& e):mesh(m),o(layout),eigen(e),groups(o.cell_groups){
        if(!std::isfinite(o.low_permittivity)||!std::isfinite(o.high_permittivity)||
           !(o.low_permittivity>0&&o.high_permittivity>o.low_permittivity)||
           !std::isfinite(o.high_material_area_fraction)||o.high_material_area_fraction<0||
           o.high_material_area_fraction>1||!std::isfinite(o.min_relative_gap)||!(o.min_relative_gap>0)||
           !std::isfinite(o.projected_tolerance)||!(o.projected_tolerance>0&&o.projected_tolerance<=1)||
           o.max_iterations==0||o.max_iterations>10000||o.max_line_search_trials==0||o.max_line_search_trials>64||
           o.mode_index>=e.max_modes||e.max_modes-o.mode_index<2||
           (o.objective!=ScalarCavityLayoutObjective::MinimizeEigenvalue&&o.objective!=ScalarCavityLayoutObjective::MatchEigenvalue)||
           (o.objective==ScalarCavityLayoutObjective::MatchEigenvalue&&
            (!std::isfinite(o.target_scaled_eigenvalue)||!(o.target_scaled_eigenvalue>0))))
            throw std::invalid_argument("Scalar cavity layout bounds, objective, gap or eigen controls invalid.");
        eigen.max_modes=o.mode_index+2;
        mesh.validate();const auto cells=mesh.elements.size();
        if(groups.empty()){groups.resize(cells);std::iota(groups.begin(),groups.end(),std::size_t{0});}
        if(cells==0||groups.size()!=cells||
           std::any_of(groups.begin(),groups.end(),[&](auto g){return g>=cells;}))
            throw std::invalid_argument("Scalar cavity layout requires valid cell groups.");
        weights.assign(*std::max_element(groups.begin(),groups.end())+1,0.);
        long double xmin=mesh.nodes.front().x,xmax=xmin,ymin=mesh.nodes.front().y,ymax=ymin;
        for(auto p:mesh.nodes){xmin=std::min(xmin,static_cast<long double>(p.x));xmax=std::max(xmax,static_cast<long double>(p.x));ymin=std::min(ymin,static_cast<long double>(p.y));ymax=std::max(ymax,static_cast<long double>(p.y));}
        const double L=checked(std::max(xmax-xmin,ymax-ymin));if(!(L>0))throw std::invalid_argument("Invalid scalar cavity scale.");
        long double total=0;
        for(std::size_t c=0;c<cells;++c){
            auto t=mesh.elements[c];auto p=mesh.nodes[t[0]],q=mesh.nodes[t[1]],r=mesh.nodes[t[2]];
            const long double ax=(static_cast<long double>(q.x)-p.x)/L,ay=(static_cast<long double>(q.y)-p.y)/L;
            const long double bx=(static_cast<long double>(r.x)-p.x)/L,by=(static_cast<long double>(r.y)-p.y)/L;
            const auto a=std::abs(ax*by-ay*bx)/2;
            if(!(a>0)||!std::isfinite(a))throw std::invalid_argument("Invalid normalized cavity triangle area.");
            area.push_back(a);weights[groups[c]]+=a;total+=a;
        }
        if(!(total>0)||!std::isfinite(total))throw std::invalid_argument("Invalid cavity area.");
        for(auto& w:weights){w/=total;if(!(w>0)||static_cast<double>(w)==0)
            throw std::invalid_argument("Scalar cavity layout groups must be contiguous with positive area.");}
    }
    long double fraction(std::span<const double> x)const{
        long double f=0;for(std::size_t i=0;i<x.size();++i)f+=weights[i]*x[i];return f;
    }
    void validate(std::span<const double> x)const{
        if(x.size()!=weights.size()||
           !std::all_of(x.begin(),x.end(),[](double d){return std::isfinite(d)&&d>=0&&d<=1;})||
           std::abs(fraction(x)-o.high_material_area_fraction)>feasibility)
            throw std::invalid_argument("Scalar cavity layout violates box or physical-area equality.");
    }
    std::vector<double> project(std::span<const double> x,std::span<const long double> direction,double step)const{
        std::vector<double> d(x.size(),o.high_material_area_fraction);
        if(o.high_material_area_fraction==0||o.high_material_area_fraction==1)return d;
        std::vector<long double> y(x.size());
        long double lo=std::numeric_limits<long double>::infinity(),hi=-lo;
        for(std::size_t i=0;i<x.size();++i){
            y[i]=static_cast<long double>(x[i])-step*direction[i];lo=std::min(lo,y[i]-1);hi=std::max(hi,y[i]);
        }
        for(unsigned it=0;it<120;++it){
            const auto mid=std::midpoint(lo,hi);long double sum=0;
            for(std::size_t i=0;i<y.size();++i)sum+=weights[i]*std::clamp(y[i]-mid,0.L,1.L);
            if(sum>o.high_material_area_fraction)lo=mid;else hi=mid;
        }
        const auto multiplier=std::midpoint(lo,hi);
        for(std::size_t i=0;i<y.size();++i)d[i]=checked(std::clamp(y[i]-multiplier,0.L,1.L));
        validate(d);return d;
    }
    ScalarCavityLayoutEvaluation2D evaluate(std::span<const double> x)const{
        validate(x);
        ScalarCavityProblem2D p{mesh,{}};
        p.cell_relative_permittivity.reserve(groups.size());
        for(auto g:groups)p.cell_relative_permittivity.push_back(std::lerp(o.low_permittivity,o.high_permittivity,x[g]));
        auto modes=solve_scalar_optical_cavity_2d(p,eigen);
        if(!modes.converged||modes.modes.size()!=eigen.max_modes)
            throw std::runtime_error("Scalar cavity layout eigen solve did not converge.");
        auto& mode=modes.modes[o.mode_index];const auto lambda=mode.scaled_eigenvalue;
        double gap=(modes.modes[o.mode_index+1].scaled_eigenvalue-lambda)/lambda;
        if(o.mode_index)gap=std::min(gap,(lambda-modes.modes[o.mode_index-1].scaled_eigenvalue)/lambda);
        ScalarCavityLayoutEvaluation2D r;
        r.scaled_eigenvalue=lambda;r.relative_gap=gap;r.relative_original_residual=mode.relative_original_residual;
        r.operator_applications=modes.operator_applications;r.linear_iterations=modes.linear_iterations;
        r.nodal_field=std::move(mode.nodal_field);
        long double multiplier=1.;
        if(o.objective==ScalarCavityLayoutObjective::MatchEigenvalue){
            const long double err=static_cast<long double>(lambda)/o.target_scaled_eigenvalue-1.;
            r.objective=checked(.5L*err*err);multiplier=err/o.target_scaled_eigenvalue;
        }else r.objective=lambda;
        if(!(gap>=std::max(o.min_relative_gap,10*eigen.relative_tolerance)))return r;
        // Consistent mass derivative on normalized coordinates:
        // u^T dM/deps u = A/12 ((sum u)^2 + sum u^2).
        std::vector<long double> mass(weights.size());long double norm=0;
        for(std::size_t c=0;c<groups.size();++c){
            long double sum=0,squares=0;
            for(auto node:mesh.elements[c]){long double v=r.nodal_field[node];sum+=v;squares+=v*v;}
            const auto m=area[c]*(sum*sum+squares)/12;
            mass[groups[c]]+=m;norm+=p.cell_relative_permittivity[c]*m;
        }
        if(!(norm>0)||!std::isfinite(norm))throw std::runtime_error("Scalar cavity layout mass normalization invalid.");
        const long double scale=-static_cast<long double>(lambda)*(o.high_permittivity-o.low_permittivity)*multiplier/norm;
        for(auto m:mass)r.gradient.push_back(checked(scale*m));
        return r;
    }
};
double difference(std::span<const double>a,std::span<const double>b){double n=0;for(std::size_t i=0;i<a.size();++i)n=std::max(n,std::abs(a[i]-b[i]));return n;}
std::vector<long double> direction(std::span<const double> gradient,std::span<const long double> weights,long double& floor){
    std::vector<long double>d(gradient.size());
    const auto mean=std::accumulate(gradient.begin(),gradient.end(),0.L)/std::accumulate(weights.begin(),weights.end(),0.L);
    long double scale=0;
    for(std::size_t i=0;i<d.size();++i){d[i]=gradient[i]/weights[i]-mean;if(!std::isfinite(d[i]))throw std::overflow_error("Scalar cavity layout metric derivative overflow.");scale=std::max(scale,std::abs(d[i]));}
    if(floor==0)floor=scale>0?scale:1.;
    for(auto& v:d)v/=std::max(floor,scale);
    return d;
}
} // namespace

ScalarCavityLayoutEvaluation2D evaluate_scalar_cavity_layout_2d(const fem::TriangleMesh2D& mesh,
    std::span<const double> density,const ScalarCavityLayoutOptions2D& layout,const linalg::SparseSymmetricEigenOptions& eigen){
    Problem p(mesh,layout,eigen);auto r=p.evaluate(density);
    if(r.gradient.empty())throw std::invalid_argument("Scalar cavity layout selected mode is not sufficiently separated.");
    return r;
}
ScalarCavityLayoutResult2D optimize_scalar_cavity_layout_2d(const fem::TriangleMesh2D& mesh,
    const ScalarCavityLayoutOptions2D& layout,const linalg::SparseSymmetricEigenOptions& eigen){
    Problem p(mesh,layout,eigen);auto x=layout.initial_group_densities;
    if(x.empty())x.assign(p.weights.size(),layout.high_material_area_fraction);
    ScalarCavityLayoutResult2D r;
    auto evaluate=[&](std::span<const double> z){
        auto a=p.evaluate(z);++r.evaluations;r.operator_applications+=a.operator_applications;r.linear_iterations+=a.linear_iterations;return a;
    };
    auto current=evaluate(x);
    if(current.gradient.empty())throw std::invalid_argument("Scalar cavity layout initial mode is not sufficiently separated.");
    const auto record=[&](std::size_t iteration,std::size_t back,double step,const ScalarCavityLayoutEvaluation2D& a,std::span<const double> z,bool accepted){
        r.trials.push_back({iteration,back,step,a.scaled_eigenvalue,a.objective,a.relative_gap,
            checked(p.fraction(z)),accepted,a.gradient.empty(),std::vector<double>(z.begin(),z.end())});
    };
    record(0,0,0,current,x,true);
    long double floor=0;
    for(std::size_t iteration=1;iteration<=layout.max_iterations;++iteration){
        const auto d=direction(current.gradient,p.weights,floor);
        r.projected_residual=difference(x,p.project(x,d,1.));
        if(r.projected_residual<=layout.projected_tolerance){r.stop_reason=ScalarCavityLayoutStop2D::ProjectedStationary;break;}
        bool accepted=false;double step=1.;
        for(std::size_t back=0;back<layout.max_line_search_trials;++back,step*=.5){
            auto z=p.project(x,d,step);
            if(difference(x,z)==0)break;
            long double slope=0;for(std::size_t i=0;i<x.size();++i)slope+=current.gradient[i]*(static_cast<long double>(z[i])-x[i]);
            if(!(slope<0))continue;
            auto a=evaluate(z);
            accepted=!a.gradient.empty()&&a.objective<current.objective&&
                static_cast<long double>(a.objective)<=static_cast<long double>(current.objective)+1e-4L*slope;
            record(iteration,back,step,a,z,accepted);
            if(accepted){x=std::move(z);current=std::move(a);++r.accepted_steps;break;}
        }
        if(!accepted){r.stop_reason=ScalarCavityLayoutStop2D::LineSearchFailed;break;}
    }
    r.projected_residual=difference(x,p.project(x,direction(current.gradient,p.weights,floor),1.));
    if(r.projected_residual<=layout.projected_tolerance)r.stop_reason=ScalarCavityLayoutStop2D::ProjectedStationary;
    for(auto w:p.weights)r.group_area_weights.push_back(checked(w));
    for(auto g:p.groups)r.cell_densities.push_back(x[g]);
    r.group_densities=std::move(x);r.evaluation=std::move(current);return r;
}
} // namespace toxal::optics
