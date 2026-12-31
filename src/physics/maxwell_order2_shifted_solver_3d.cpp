#include "toxal/physics/maxwell_order2_shifted_solver_3d.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include "../linalg/streaming_csr_builder.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;
using Mat=std::array<W,4>;
double narrow(W v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("nonfinite shifted Hcurl transform");
    return static_cast<double>(v);
}
W norm(std::span<const double> x){
    W v=0;for(double d:x){if(!std::isfinite(d))throw std::invalid_argument("nonfinite shifted Hcurl vector");v=std::hypot(v,static_cast<W>(d));}
    return v;
}
bool same_entity(const fem::NedelecOrder2Dof3D& a,const fem::NedelecOrder2Dof3D& b){
    using E=fem::NedelecOrder2Dof3D::Entity;
    return a.entity==b.entity&&a.nodes==b.nodes&&a.mode==0&&b.mode==1&&
        ((a.entity==E::Edge&&a.nodes[0]<a.nodes[1]&&a.nodes[1]==a.nodes[2])||
         (a.entity==E::Face&&a.nodes[0]<a.nodes[1]&&a.nodes[1]<a.nodes[2]));
}
}
MaxwellOrder2ShiftedOperator3D prepare_maxwell_order2_shifted_3d(
    const MaxwellCavityOrder2Matrices3D& a,double alpha,MaxwellOrder2ShiftPreconditioner3D mode){
    const auto n=a.free_dofs.size();
    if(!n||n%2||!std::isfinite(alpha)||alpha<=0||a.stiffness.rows()!=n||a.mass.rows()!=n||
       a.stiffness.columns()!=n||a.mass.columns()!=n||
       (mode!=MaxwellOrder2ShiftPreconditioner3D::ScalarDiagonal&&mode!=MaxwellOrder2ShiftPreconditioner3D::EntityBlock))
        throw std::invalid_argument("invalid shifted Hcurl matrix or mass shift");
    for(size_t i=0;i<n;i+=2){
        const auto l=a.free_dofs[i],r=a.free_dofs[i+1];
        if(l>=a.dofs.size()||r>=a.dofs.size()||r<=l||(i&&l<=a.free_dofs[i-1])||!same_entity(a.dofs[l],a.dofs[r]))
            throw std::invalid_argument("invalid shifted Hcurl entity pairs");
    }
    MaxwellOrder2ShiftedOperator3D out;
    out.original=linalg::CsrMatrix::linear_combination(a.stiffness,1,a.mass,alpha);
    out.mass_shift=alpha;out.preconditioner=mode;
    // Whole sparse operator symmetry check before local SPD factorization.
    out.original.for_each_nonzero([&](size_t i,size_t j,double v){
        const double w=out.original.at(j,i);
        if(!std::isfinite(v)||!std::isfinite(w)||
           std::abs(static_cast<W>(v)-w)>1e-12L*std::max(std::abs(static_cast<W>(v)),std::abs(static_cast<W>(w))))
            throw std::invalid_argument("asymmetric shifted Hcurl operator");
    });
    out.blocks.reserve(n/2);
    for(size_t i=0;i<n;i+=2){
        const W aa=out.original.at(i,i),dd=out.original.at(i+1,i+1);
        const W bb=(static_cast<W>(out.original.at(i,i+1))+out.original.at(i+1,i))/2;
        if(aa<=0||dd<=0)throw std::invalid_argument("nonpositive shifted Hcurl principal diagonal");
        const W sa=std::sqrt(aa),sd=std::sqrt(dd);
        W rho=bb/sa/sd;
        if(mode==MaxwellOrder2ShiftPreconditioner3D::ScalarDiagonal)rho=0;
        const W rem=(1-rho)*(1+rho);
        if(!(rem>0))throw std::invalid_argument("nonpositive shifted Hcurl entity block");
        const W s=std::sqrt(rem);
        out.blocks.push_back({narrow(1/sa),narrow(-rho/sa/s),narrow(1/sd/s)});
        const double bound=narrow(std::hypot(sa,sd)); // ||L||2 <= ||L||F
        out.largest_left_factor_norm_bound=std::max(out.largest_left_factor_norm_bound,bound);
        if(out.blocks.back().t00==0||out.blocks.back().t11==0||bound==0)
            throw std::overflow_error("unrepresentable shifted Hcurl block transform");
    }
    // Accumulate each original 2×2 block once in extended precision;
    // transform with T_i^T A_ij T_j, write exact symmetric counterpart.
    std::map<std::pair<size_t,size_t>,Mat> parts;
    out.original.for_each_nonzero([&](size_t i,size_t j,double v){
        const size_t r=i/2,c=j/2;
        if(r<=c)parts[{r,c}][(i%2)*2+j%2]=v;
    });
    linalg::detail::StreamingCsrBuilder builder(n,n);
    for(const auto& [key,mat]:parts){
        const auto [r,c]=key;const auto& u=out.blocks[r];const auto& v=out.blocks[c];
        const Mat right{mat[0]*v.t00,mat[0]*v.t01+mat[1]*v.t11,
                        mat[2]*v.t00,mat[2]*v.t01+mat[3]*v.t11};
        const Mat z{u.t00*right[0],u.t00*right[1],
                    u.t01*right[0]+u.t11*right[2],u.t01*right[1]+u.t11*right[3]};
        for(size_t i=0;i<2;i++)for(size_t j=0;j<2;j++){
            if(r==c&&j<i)continue;
            const double val=narrow(r==c&&i!=j?(z[1]+z[2])/2:z[2*i+j]);
            builder.add(2*r+i,2*c+j,val);
            if(r!=c||i!=j)builder.add(2*c+j,2*r+i,val);
        }
    }
    out.scaled=std::move(builder).finish();
    return out;
}
MaxwellOrder2ShiftedResult3D solve_maxwell_order2_shifted_3d(
    const MaxwellOrder2ShiftedOperator3D& a,std::span<const double> b,size_t iterations,double rel,double abs){
    const size_t n=a.original.rows();
    if(!n||a.original.columns()!=n||a.scaled.rows()!=n||a.scaled.columns()!=n||n%2||a.blocks.size()!=n/2||
       b.size()!=n||!iterations||!std::isfinite(rel)||rel<0||!std::isfinite(abs)||abs<0||(rel==0&&abs==0)||
       !std::isfinite(a.largest_left_factor_norm_bound)||a.largest_left_factor_norm_bound<=0)
        throw std::invalid_argument("invalid shifted Hcurl solve options");
    MaxwellOrder2ShiftedResult3D out;
    const W bn=norm(b);out.original_rhs_norm=narrow(bn);
    const W goal=std::max(static_cast<W>(abs),static_cast<W>(rel)*bn);
    out.original_target=narrow(goal);
    std::vector<double> rhs(n);
    for(size_t i=0;i<n;i+=2){
        const auto t=a.blocks[i/2];
        if(!std::isfinite(t.t00)||!std::isfinite(t.t01)||!std::isfinite(t.t11)||t.t00<=0||t.t11<=0)
            throw std::invalid_argument("invalid shifted Hcurl transform block");
        rhs[i]=narrow(static_cast<W>(t.t00)*b[i]);
        rhs[i+1]=narrow(static_cast<W>(t.t01)*b[i]+static_cast<W>(t.t11)*b[i+1]);
    }
    // Sufficient scaled absolute target from conservative L norm bound.
    // Guard the original residual independently, including roundoff in the
    // materialized congruence and reconstruction.
    double scaled_goal=narrow(.5L*goal/a.largest_left_factor_norm_bound);
    if(scaled_goal==0)scaled_goal=std::numeric_limits<double>::denorm_min();
    linalg::SolverOptions options{iterations,0.,scaled_goal,linalg::PreconditionerType::None};
    out.scaled_solver=linalg::solve_conjugate_gradient(a.scaled,rhs,options);
    out.field.resize(n);
    for(size_t i=0;i<n;i+=2){
        const auto t=a.blocks[i/2];const auto& x=out.scaled_solver.solution;
        out.field[i]=narrow(static_cast<W>(t.t00)*x[i]+static_cast<W>(t.t01)*x[i+1]);
        out.field[i+1]=narrow(static_cast<W>(t.t11)*x[i+1]);
    }
    const auto ax=a.original.multiply(out.field);W rn=0;
    for(size_t i=0;i<n;i++)rn=std::hypot(rn,static_cast<W>(b[i])-ax[i]);
    out.original_residual_norm=narrow(rn);out.original_relative_residual=bn==0?(rn==0?0:std::numeric_limits<double>::infinity()):narrow(rn/bn);
    out.converged=out.scaled_solver.converged&&rn<=goal;
    return out;
}
}
