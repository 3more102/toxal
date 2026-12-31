#include "toxal/physics/scalar_cavity_spectral_order_2d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;
void validate(const ScalarCavityInertiaOptions2D& o,std::size_t n){
    if(!o.maximum_dimension||o.maximum_dimension>1024||
       !std::isfinite(o.pivot_relative_tolerance)||o.pivot_relative_tolerance<=0||
       o.pivot_relative_tolerance>=1)throw std::invalid_argument("invalid cavity inertia options");
    if(n>o.maximum_dimension)throw std::length_error("cavity inertia dense dimension limit");
}
ScalarCavityInertia2D inertia(const ScalarCavityMatrices2D& a,double shift,
                             const ScalarCavityInertiaOptions2D& o){
    const auto n=a.free_nodes.size();
    if(!std::isfinite(shift))throw std::invalid_argument("nonfinite cavity shift");
    std::vector<W> d(n*n);
    auto at=[&](std::size_t i,std::size_t j)->W&{return d[i*n+j];};
    W original=0;
    a.stiffness.for_each_nonzero([&](auto i,auto j,double v){at(i,j)=v;original=std::max(original,std::abs(static_cast<W>(v)));});
    a.mass.for_each_nonzero([&](auto i,auto j,double v){const W term=static_cast<W>(shift)*v;at(i,j)-=term;original=std::max(original,std::abs(term));});
    for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){
        if(!std::isfinite(at(i,j))||at(i,j)!=at(j,i))throw std::runtime_error("invalid shifted symmetric cavity matrix");
        original=std::max(original,std::abs(at(i,j)));
    }
    ScalarCavityInertia2D out{};out.shift=shift;
    if(original==0){out.unresolved=n;return out;}
    for(auto& v:d)v/=original;
    W minp=std::numeric_limits<W>::infinity(),growth=1;
    auto swap_index=[&](std::size_t i,std::size_t j){
        if(i==j)return;
        for(std::size_t k=0;k<n;++k)std::swap(at(i,k),at(j,k));
        for(std::size_t k=0;k<n;++k)std::swap(at(k,i),at(k,j));
    };
    for(std::size_t k=0;k<n;){
        W diag=0,off=0;std::size_t i0=k,i1=k,j1=k;
        for(std::size_t i=k;i<n;++i){
            if(std::abs(at(i,i))>diag){diag=std::abs(at(i,i));i0=i;}
            for(std::size_t j=i+1;j<n;++j)if(std::abs(at(i,j))>off){off=std::abs(at(i,j));i1=i;j1=j;}
        }
        if(!std::isfinite(diag)||!std::isfinite(off))throw std::overflow_error("cavity inertia Schur overflow");
        growth=std::max(growth,std::max(diag,off));
        const W tolerance=o.pivot_relative_tolerance*growth;
        if(std::max(diag,off)<=tolerance){out.unresolved=n-k;break;}
        if(diag>=off/2){
            swap_index(k,i0);const W p=at(k,k);
            if(std::abs(p)<=tolerance){out.unresolved=n-k;break;}
            minp=std::min(minp,std::abs(p));++out.one_by_one_pivots;
            if(p<0)++out.negative;else ++out.positive;
            for(std::size_t i=k+1;i<n;++i)for(std::size_t j=i;j<n;++j){
                const W v=at(i,j)-(at(i,k)/p)*at(j,k);
                at(i,j)=at(j,i)=v;
            }
            ++k;
        }else{
            // Dominant off-diagonal gives an indefinite 2x2 pivot; swapping
            // preserves the remaining indices (i1<j1).
            swap_index(k,i1);swap_index(k+1,j1);
            const W p=at(k,k),q=at(k+1,k+1),r=at(k,k+1);
            const W mid=(p+q)/2,rad=std::hypot((p-q)/2,r);
            const W lo=mid-rad,hi=mid+rad;
            if(-lo<=tolerance||hi<=tolerance){out.unresolved=n-k;break;}
            minp=std::min({minp,-lo,hi});++out.two_by_two_pivots;
            ++out.negative;++out.positive;
            const W det=p*q-r*r;
            for(std::size_t i=k+2;i<n;++i){
                const W vi=at(i,k),wi=at(i,k+1);
                const W x=(q*vi-r*wi)/det,y=(p*wi-r*vi)/det;
                for(std::size_t j=i;j<n;++j){
                    const W v=at(i,j)-x*at(j,k)-y*at(j,k+1);
                    at(i,j)=at(j,i)=v;
                }
            }
            k+=2;
        }
        // Do not allow a NaN Schur entry to disappear in max comparisons.
        for(std::size_t i=k;i<n;++i)for(std::size_t j=i;j<n;++j)
            if(!std::isfinite(at(i,j)))throw std::overflow_error("cavity inertia nonfinite Schur entry");
    }
    out.minimum_accepted_scaled_pivot=std::isfinite(minp)?static_cast<double>(minp):0;
    out.maximum_schur_growth=static_cast<double>(growth);
    if(!std::isfinite(out.maximum_schur_growth))throw std::overflow_error("cavity inertia growth exceeds range");
    out.resolved=(out.unresolved==0&&out.negative+out.positive==n);
    return out;
}
W dot(std::span<const double>a,std::span<const double>b){W s=0;for(std::size_t i=0;i<a.size();++i)s+=static_cast<W>(a[i])*b[i];return s;}
}
std::vector<ScalarCavityInertia2D> count_scalar_cavity_modes_below_2d(
    const ScalarCavityProblem2D&p,std::span<const double> shifts,const ScalarCavityInertiaOptions2D&o){
    auto a=assemble_scalar_optical_cavity_2d(p);validate(o,a.free_nodes.size());
    std::vector<ScalarCavityInertia2D> out;out.reserve(shifts.size());
    for(double s:shifts)out.push_back(inertia(a,s,o));
    return out;
}
ScalarCavityOrderAudit2D audit_scalar_cavity_spectral_order_2d(const ScalarCavityProblem2D&p,
    const ScalarCavityResult2D& r,const ScalarCavityOrderOptions2D&o){
    auto a=assemble_scalar_optical_cavity_2d(p);validate(o.inertia,a.free_nodes.size());
    auto valid=[](double v){return std::isfinite(v)&&v>0&&v<1;};
    if(!valid(o.cluster_relative_radius)||!valid(o.maximum_action_residual)||!valid(o.maximum_mass_orthogonality_error))
        throw std::invalid_argument("invalid spectral audit tolerances");
    ScalarCavityOrderAudit2D out;
    if(r.modes.empty()||r.modes.size()>a.free_nodes.size())return out;
    out.residuals_pass=out.orthogonality_pass=out.boundary_pass=true;
    std::vector<std::vector<double>> x;std::vector<bool> free(p.mesh.nodes.size());
    for(auto i:a.free_nodes)free[i]=true;
    double previous=0;
    for(const auto& mode:r.modes){
        const double lambda=mode.scaled_eigenvalue;
        if(!std::isfinite(lambda)||lambda<=0||lambda<previous||mode.nodal_field.size()!=free.size()){
            out.residuals_pass=false;return out;
        }
        previous=lambda;
        for(std::size_t i=0;i<free.size();++i){
            if(!std::isfinite(mode.nodal_field[i])){out.residuals_pass=false;return out;}
            if(!free[i]&&mode.nodal_field[i]!=0)out.boundary_pass=false;
        }
        std::vector<double> v;v.reserve(a.free_nodes.size());
        for(auto i:a.free_nodes)v.push_back(mode.nodal_field[i]);
        auto mv=a.mass.multiply(v),kv=a.stiffness.multiply(v);
        const W mass=dot(v,mv);
        if(!std::isfinite(mass)||mass<=0){out.residuals_pass=false;return out;}
        W res=0,kn=0,mn=0;
        for(std::size_t i=0;i<v.size();++i){
            res=std::hypot(res,static_cast<W>(kv[i])-lambda*static_cast<W>(mv[i]));
            kn=std::hypot(kn,static_cast<W>(kv[i]));mn=std::hypot(mn,static_cast<W>(mv[i]));
        }
        double rel=static_cast<double>(res/(kn+lambda*mn));
        out.action_residuals.push_back(rel);
        if(!std::isfinite(rel)||rel>o.maximum_action_residual)out.residuals_pass=false;
        out.maximum_mass_orthogonality_error=std::max(out.maximum_mass_orthogonality_error,static_cast<double>(std::abs(mass-1)));
        for(const auto& prior:x){
            const W cross=std::abs(dot(prior,mv));
            if(!std::isfinite(cross)){out.orthogonality_pass=false;return out;}
            out.maximum_mass_orthogonality_error=std::max(out.maximum_mass_orthogonality_error,static_cast<double>(cross));
        }
        x.push_back(std::move(v));
    }
    out.orthogonality_pass=out.maximum_mass_orthogonality_error<=o.maximum_mass_orthogonality_error;
    bool counts=true;
    for(std::size_t i=0;i<r.modes.size();){
        const auto lower=r.modes[i].scaled_eigenvalue*(1-o.cluster_relative_radius);
        auto upper=r.modes[i].scaled_eigenvalue*(1+o.cluster_relative_radius);
        std::size_t j=i+1;
        while(j<r.modes.size()&&r.modes[j].scaled_eigenvalue*(1-o.cluster_relative_radius)<=upper){
            upper=r.modes[j].scaled_eigenvalue*(1+o.cluster_relative_radius);++j;
        }
        ScalarCavityOrderGroup2D g;g.first_mode=i;g.mode_count=j-i;g.lower=lower;g.upper=upper;
        g.lower_count=inertia(a,lower,o.inertia);g.upper_count=inertia(a,upper,o.inertia);
        g.ordered_complete=g.lower_count.resolved&&g.upper_count.resolved&&
            g.lower_count.negative==i&&g.upper_count.negative==j;
        counts=counts&&g.ordered_complete;out.groups.push_back(g);i=j;
    }
    out.ordered_prefix=r.converged&&out.residuals_pass&&out.boundary_pass&&out.orthogonality_pass&&counts;
    return out;
}
}
