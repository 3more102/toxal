#include "toxal/fem/poisson_1d.hpp"
#include "toxal/linalg/csr_matrix.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::fem {
namespace {
using Local = std::array<double,3>;
void finite(double x,const char* message){
    if(!std::isfinite(x))throw std::overflow_error(message);
}
void add(double& target,double value){
    target+=value;
    finite(target,"Quadratic Poisson load/residual is not representable.");
}
double norm(std::span<const double> v){
    double answer=0;
    for(double x:v)answer=std::hypot(answer,x);
    finite(answer,"Quadratic Poisson residual norm is not representable.");
    return answer;
}
}
Poisson1DQuadraticResult solve_poisson_1d_p2(
    const Poisson1DProblem& p,Poisson1DQuadraticSolve mode,
    const linalg::SolverOptions& options
){
    if(!std::isfinite(p.length)||p.length<=0||p.elements==0||
       !std::isfinite(p.conductivity)||p.conductivity<=0||!p.source||
       !std::isfinite(p.left_value)||!std::isfinite(p.right_value))
        throw std::invalid_argument("Invalid quadratic Poisson problem.");
    if(mode!=Poisson1DQuadraticSolve::Full&&mode!=Poisson1DQuadraticSolve::Condensed)
        throw std::invalid_argument("Unknown quadratic Poisson solve mode.");
    const bool condensed=mode==Poisson1DQuadraticSolve::Condensed;
    if(p.elements>(std::vector<double>().max_size()-1U)/2U||
       p.elements>std::vector<Local>().max_size()||
       p.elements>(std::vector<linalg::Triplet>().max_size()-2U)/(condensed?4U:9U))
        throw std::length_error("Quadratic Poisson mesh exceeds storage capacity.");
    const std::size_t n=2*p.elements+1;
    const std::size_t d=condensed?p.elements+1:n;
    const double h=p.length/static_cast<double>(p.elements);
    const double stiffness=p.conductivity/h;
    const double third=stiffness/3;
    if(!(h>0)||!(third>0)||!std::isfinite(16*third))
        throw std::overflow_error("Quadratic Poisson element stiffness is not representable.");
    Poisson1DQuadraticResult out;
    out.coordinates.resize(n);
    for(std::size_t i=0;i<n;++i){
        out.coordinates[i]=p.length*(static_cast<double>(i)/static_cast<double>(n-1));
        if(i&&!(out.coordinates[i]>out.coordinates[i-1]))
            throw std::overflow_error("Quadratic Poisson coordinates are not distinct.");
    }
    const double v=0.5*std::sqrt(3./5.);
    const std::array<double,3> xi{0.5-v,0.5,0.5+v};
    const std::array<double,3> weights{5./18.,4./9.,5./18.};
    const std::array<std::array<double,3>,3> K{{
        {{7*third,-8*third,third}},
        {{-8*third,16*third,-8*third}},
        {{third,-8*third,7*third}}}};
    std::vector<Local> loads(p.elements);
    std::vector<double> rhs(d,0);
    std::vector<linalg::Triplet> entries;
    entries.reserve((condensed?4U:9U)*p.elements+2);
    auto matrix_add=[&](std::size_t i,std::size_t j,double value){
        if(i==0||i==d-1)return;
        if(j==0||j==d-1)
            add(rhs[i],-value*(j==0?p.left_value:p.right_value));
        else entries.push_back({i,j,value});
    };
    for(std::size_t e=0;e<p.elements;++e){
        auto& F=loads[e];
        for(std::size_t q=0;q<3;++q){
            const double t=xi[q];
            const double f=p.source(out.coordinates[2*e]+h*t);
            if(!std::isfinite(f))throw std::invalid_argument("Quadratic Poisson source is non-finite.");
            const Local shape{(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)};
            for(std::size_t i=0;i<3;++i)add(F[i],(f*shape[i])*(h*weights[q]));
        }
        if(condensed){
            // Schur complement for the midpoint's scalar row:
            // Kvv - Kvm*Kmm^-1*Kmv = (k/h) [[1,-1],[-1,1]],
            // Fv - Kvm*Kmm^-1*Fm = Fv + Fm/2.
            add(rhs[e],F[0]+0.5*F[1]);add(rhs[e+1],F[2]+0.5*F[1]);
            matrix_add(e,e,stiffness);matrix_add(e,e+1,-stiffness);
            matrix_add(e+1,e,-stiffness);matrix_add(e+1,e+1,stiffness);
        }else{
            for(std::size_t i=0;i<3;++i){
                add(rhs[2*e+i],F[i]);
                for(std::size_t j=0;j<3;++j)matrix_add(2*e+i,2*e+j,K[i][j]);
            }
        }
    }
    entries.push_back({0,0,1});entries.push_back({d-1,d-1,1});
    rhs.front()=p.left_value;rhs.back()=p.right_value;
    std::vector<double> initial(d,0);
    initial.front()=p.left_value;initial.back()=p.right_value;
    const auto matrix=linalg::CsrMatrix::from_triplets(d,d,entries);
    out.linear_solver=linalg::solve_conjugate_gradient(matrix,rhs,options,initial);
    out.values.resize(n);
    if(condensed){
        for(std::size_t i=0;i<d;++i)out.values[2*i]=out.linear_solver.solution[i];
        for(std::size_t e=0;e<p.elements;++e){
            out.values[2*e+1]=0.5*out.values[2*e]+0.5*out.values[2*e+2]+loads[e][1]/K[1][1];
            finite(out.values[2*e+1],"Quadratic Poisson midpoint recovery is not representable.");
        }
    }else out.values=out.linear_solver.solution;
    std::vector<double> r(n,0);
    auto residual=[&](const std::vector<double>& u){
        std::fill(r.begin(),r.end(),0);
        for(std::size_t e=0;e<p.elements;++e){
            const double l=u[2*e],m=u[2*e+1],hnode=u[2*e+2];
            // Difference form preserves the constant-field nullspace.
            const double left=l-m,right=hnode-m;
            add(r[2*e],loads[e][0]-third*(7*left+right));
            add(r[2*e+1],loads[e][1]+8*third*(left+right));
            add(r[2*e+2],loads[e][2]-third*(left+7*right));
        }
        r.front()=r.back()=0;
        return norm(r);
    };
    std::vector<double> full_initial(n,0);
    full_initial.front()=p.left_value;full_initial.back()=p.right_value;
    out.full_initial_residual_norm=residual(full_initial);
    out.full_residual_norm=residual(out.values);
    const double threshold=std::max(options.absolute_tolerance,options.relative_tolerance*out.full_initial_residual_norm);
    finite(threshold,"Quadratic Poisson full convergence threshold is not representable.");
    out.full_system_converged=out.linear_solver.converged&&out.full_residual_norm<=threshold;
    return out;
}
}
