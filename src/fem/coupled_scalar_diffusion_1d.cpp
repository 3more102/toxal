#include "toxal/fem/coupled_scalar_diffusion_1d.hpp"
#include "../linalg/cg_preconditioner.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::fem {
namespace {
using W=long double;
using linalg::CsrMatrix;
double checked(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("coupled diffusion outside finite binary64 range");
    return static_cast<double>(x);
}
std::size_t validate(const CoupledScalarDiffusion1D&p){
    auto n=p.exchange.size();
    if(!n||n>std::numeric_limits<std::size_t>::max()/10||p.u_edge.size()!=n+1||p.v_edge.size()!=n+1)
        throw std::invalid_argument("coupled diffusion edge/exchange dimensions");
    for(const auto* es:{&p.u_edge,&p.v_edge})for(double e:*es)
        if(!std::isfinite(e)||e<=0)throw std::invalid_argument("edge conductance must be positive finite");
    for(double g:p.exchange)if(!std::isfinite(g)||g<0)
        throw std::invalid_argument("exchange must be nonnegative finite");
    return n;
}
double diagonal(W left,W right,W exchange,bool left_boundary,bool right_boundary){
    const W exact=left+right+exchange;
    auto d=checked(exact);
    // Direct upward rounding of a positive sum preserves weak diagonal
    // dominance. At anchored rows require a representable strict margin.
    // No larger perturbation than a single neighboring binary64 value.
    const W off=(left_boundary?0:left)+(right_boundary?0:right)+exchange;
    if(static_cast<W>(d)<exact||((left_boundary||right_boundary)&&static_cast<W>(d)<=off))
        d=std::nextafter(d,std::numeric_limits<double>::infinity());
    if(!std::isfinite(d)||!(d>exchange)||static_cast<W>(d)<off||
       ((left_boundary||right_boundary)&&static_cast<W>(d)<=off))
        throw std::overflow_error("coupled diffusion diagonal dominance lost");
    return d;
}
// Stable tridiagonal graph LDL: if p_i=e_(i+1)+t_i then the
// left effective conductance at i+1 is e_(i+1)*t_i/(e_(i+1)+t_i).
// This avoids subtracting nearly equal large conductance terms in p_next.
struct Factor {
    std::vector<W> pivot,lower,work;
    Factor(std::span<const W> e,std::span<const W> r){
        const auto n=r.size();pivot.resize(n);lower.resize(n-1);work.resize(n);
        W t=e[0]+r[0];
        for(std::size_t i=0;i<n;++i){
            const W d=e[i+1]+t;
            if(!std::isfinite(d)||!(d>0)||!(t>0))throw std::overflow_error("invalid coupled block pivot");
            pivot[i]=d;
            if(i+1<n){
                lower[i]=-e[i+1]/d;
                // Multiply smaller component by a ratio bounded by one.
                const W eff=t<e[i+1]?t*(e[i+1]/d):e[i+1]*(t/d);
                t=eff+r[i+1];
            }
        }
    }
    void solve(){
        for(std::size_t i=1;i<work.size();++i)work[i]-=lower[i-1]*work[i-1];
        for(std::size_t i=0;i<work.size();++i)work[i]/=pivot[i];
        for(std::size_t i=work.size()-1;i>0;--i)work[i-1]-=lower[i-1]*work[i];
    }
    std::size_t coefficients()const{return pivot.size()+lower.size();}
};
struct Blocks {
    CoupledScalarBlockBasis basis;
    Factor a,b;
    std::size_t calls{};
    static Factor make(const CoupledScalarDiffusion1D&p,CoupledScalarBlockBasis basis,bool second){
        const auto n=p.exchange.size();std::vector<W> e(n+1),r(n);
        if(basis!=CoupledScalarBlockBasis::Fields&&basis!=CoupledScalarBlockBasis::SumDifference)
            throw std::invalid_argument("invalid coupled scalar block basis");
        for(std::size_t i=0;i<=n;++i)e[i]=basis==CoupledScalarBlockBasis::Fields?
            (second?p.v_edge[i]:p.u_edge[i]):(static_cast<W>(p.u_edge[i])+p.v_edge[i])/2;
        for(std::size_t i=0;i<n;++i)r[i]=basis==CoupledScalarBlockBasis::Fields?
            p.exchange[i]:(second?2*static_cast<W>(p.exchange[i]):0);
        return Factor(e,r);
    }
    Blocks(const CoupledScalarDiffusion1D&p,CoupledScalarBlockBasis basis_):basis(basis_),
        a(make(p,basis,false)),b(make(p,basis,true)){}
    void apply(std::span<const double> rhs,std::span<double> out){
        ++calls;const bool rotate=basis==CoupledScalarBlockBasis::SumDifference;
        // Equivalent to orthonormal T without square roots: apply Tbar then
        // return Tbar^T/2 (Tbar=[[1,1],[1,-1]]).
        for(std::size_t i=0;i<a.work.size();++i){
            W u=rhs[2*i],v=rhs[2*i+1];
            if(!std::isfinite(u)||!std::isfinite(v))throw std::invalid_argument("nonfinite coupled RHS");
            a.work[i]=rotate?u+v:u;b.work[i]=rotate?u-v:v;
        }
        a.solve();b.solve();
        for(std::size_t i=0;i<a.work.size();++i){
            out[2*i]=checked(rotate?(a.work[i]+b.work[i])/2:a.work[i]);
            out[2*i+1]=checked(rotate?(a.work[i]-b.work[i])/2:b.work[i]);
        }
    }
};
}
CsrMatrix assemble_coupled_scalar_diffusion_1d(const CoupledScalarDiffusion1D&p){
    const auto n=validate(p);
    std::vector<linalg::Triplet> entries;entries.reserve(8*n);
    for(std::size_t i=0;i<n;++i){
        const double g=p.exchange[i];
        entries.push_back({2*i,2*i,diagonal(p.u_edge[i],p.u_edge[i+1],g,i==0,i+1==n)});
        entries.push_back({2*i+1,2*i+1,diagonal(p.v_edge[i],p.v_edge[i+1],g,i==0,i+1==n)});
        if(g!=0){entries.push_back({2*i,2*i+1,-g});entries.push_back({2*i+1,2*i,-g});}
        if(i+1<n)for(unsigned k=0;k<2;++k){
            const double e=(k?p.v_edge:p.u_edge)[i+1];const auto j=2*i+k;
            entries.push_back({j,j+2,-e});entries.push_back({j+2,j,-e});
        }
    }
    return CsrMatrix::from_triplets(2*n,2*n,entries);
}
std::vector<double> apply_coupled_scalar_block_inverse_1d(const CoupledScalarDiffusion1D&p,
    std::span<const double> rhs,CoupledScalarBlockBasis basis){
    const auto n=validate(p);
    if(rhs.size()!=2*n)throw std::invalid_argument("coupled RHS size mismatch");
    // Apply the same assembly range contract as the CG entry point without
    // allocating CSR merely for a diagnostic inverse.
    for(std::size_t i=0;i<n;++i){
        (void)diagonal(p.u_edge[i],p.u_edge[i+1],p.exchange[i],i==0,i+1==n);
        (void)diagonal(p.v_edge[i],p.v_edge[i+1],p.exchange[i],i==0,i+1==n);
    }
    Blocks block(p,basis);std::vector<double> out(rhs.size());block.apply(rhs,out);return out;
}
CoupledScalarBlockResult solve_coupled_scalar_block_cg_1d(const CoupledScalarDiffusion1D&p,
    std::span<const double> rhs,CoupledScalarBlockBasis basis,const linalg::SolverOptions&o,
    std::span<const double> initial){
    const auto n=validate(p);
    if(rhs.size()!=2*n||o.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("invalid coupled block CG RHS or secondary preconditioner");
    auto matrix=assemble_coupled_scalar_diffusion_1d(p);Blocks block(p,basis);
    linalg::detail::CgInverseAction action{&block,[](void* x,std::span<const double> r,std::span<double> z){
        static_cast<Blocks*>(x)->apply(r,z);
    }};
    CoupledScalarBlockResult out;
    out.solver=linalg::detail::solve_cg_with_inverse_action(matrix,rhs,o,action,initial);
    const auto ax=matrix.multiply(out.solver.solution);
    W norm=0;
    for(std::size_t i=0;i<rhs.size();++i)norm=std::hypot(norm,static_cast<W>(rhs[i])-ax[i]);
    out.original_residual_norm=checked(norm);
    const W target=std::max(static_cast<W>(o.absolute_tolerance),static_cast<W>(o.relative_tolerance)*out.solver.initial_residual_norm);
    if(out.solver.converged&&(out.original_residual_norm>target||!std::isfinite(out.original_residual_norm))){
        out.solver.converged=false;
        out.solver.message="Independent original coupled residual exceeds tolerance.";
    }
    out.inverse_applications=block.calls;out.factor_coefficients=block.a.coefficients()+block.b.coefficients();return out;
}
}
