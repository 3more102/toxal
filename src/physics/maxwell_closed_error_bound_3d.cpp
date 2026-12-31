#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double; using Z=std::complex<W>; using C=std::complex<double>;
W sq(Z x){return std::norm(x);}
bool finite(double x){return std::isfinite(x);}
double narrow(W x){
    const auto y=static_cast<double>(x);
    if(!std::isfinite(x)||x<0||!finite(y)||(x>0&&y==0))
        throw std::overflow_error("Maxwell bound outside representable numerical range");
    return y;
}
std::vector<Z> action(const linalg::CsrMatrix& m,const std::vector<Z>& x) {
    std::vector<Z> v(m.rows());
    m.for_each_nonzero([&](size_t i,size_t j,double a){v[i]+=static_cast<W>(a)*x[j];});
    return v;
}
}
ClosedMaxwellErrorBound3D ClosedMaxwellResponse3D::audit_error_bound(
    const ClosedMaxwellResponsePoint3D& p,std::span<const C> load,
    std::span<const C> trial,const ClosedMaxwellErrorBoundOptions3D& o)const {
    const auto& a=matrices_; const size_t n=a.free_edges.size();
    if(!finite(p.vacuum_wavenumber)||p.vacuum_wavenumber<=0||
       !finite(p.loss_tangent)||p.loss_tangent<=0||
       load.size()!=a.edges.size()||trial.size()!=a.edges.size()||o.maximum_mass_cg_steps>10000)
        throw std::invalid_argument("Invalid passive closed Maxwell error-bound input");
    std::vector<size_t> free(a.edges.size(),n);std::vector<Z> x(n),r(n);
    for(size_t i=0;i<n;++i)free[a.free_edges[i]]=i;
    for(size_t i=0;i<a.edges.size();++i){
        if(!finite(load[i].real())||!finite(load[i].imag())||
           !finite(trial[i].real())||!finite(trial[i].imag()))
            throw std::invalid_argument("Nonfinite Maxwell error-bound data");
        if(free[i]==n){if(trial[i]!=C{})throw std::invalid_argument("Trial violates homogeneous PEC");}
        else{x[free[i]]=Z(trial[i].real(),trial[i].imag());r[free[i]]=Z(load[i].real(),load[i].imag());}
    }
    const W k2=static_cast<W>(p.vacuum_wavenumber)*p.vacuum_wavenumber;
    const W beta=k2*p.loss_tangent;
    (void)narrow(k2);(void)narrow(beta);
    // Reference tetra lowest-order edge mass eigenvalues are 1/60, four
    // 1/24, 1/6. Covariant Piola gives local M >= eps*det(J) /
    // (60*||J||_F^2) I; sign permutations preserve it. Sum on free DOFs.
    // Factor 1/2 deliberately leaves slack for ordinary rounding, NOT an
    // interval or machine-arithmetic certification.
    std::vector<W> d(n);
    for(size_t t=0;t<mesh_.elements.size();++t){
        const auto cell=fem::make_nedelec_tetrahedron_3d(mesh_,t);
        const auto q=mesh_.nodes[mesh_.elements[t][0]];
        W j2=0.;
        for(unsigned v=1;v<4;++v){const auto h=mesh_.nodes[mesh_.elements[t][v]];
            const W dx=static_cast<W>(h.x)-q.x,dy=static_cast<W>(h.y)-q.y,dz=static_cast<W>(h.z)-q.z;
            j2+=dx*dx+dy*dy+dz*dz;}
        const W dj=static_cast<W>(materials_[t].relative_permittivity.real())*cell.volume/(20*j2);
        if(!(dj>0)||!std::isfinite(dj))throw std::runtime_error("Invalid Maxwell cell mass lower estimate");
        for(const auto& edge:cell.edges){
            auto it=std::lower_bound(a.edges.begin(),a.edges.end(),edge);
            if(it==a.edges.end()||*it!=edge)throw std::logic_error("Maxwell bound edge mismatch");
            const size_t i=free[static_cast<size_t>(it-a.edges.begin())]; if(i<n)d[i]+=dj;
        }
    }
    const W dmin=*std::min_element(d.begin(),d.end());if(!(dmin>0))throw std::runtime_error("No positive Maxwell mass lower estimate");
    // Evaluate the original pencil entrywise, rather than subtracting two
    // independently summed Kx and k²Mx vectors near cancellation. FMA
    // recovers the low term of the exact double-input k*k; the real pencil
    // entries use fused operations and row sums use Neumaier compensation.
    // This reduces cancellation, but is not interval arithmetic.
    const double k2hi=p.vacuum_wavenumber*p.vacuum_wavenumber;
    const double k2lo=std::fma(p.vacuum_wavenumber,p.vacuum_wavenumber,-k2hi);
    std::vector<Z> correction(n);
    const auto add=[&](size_t i,Z term){
        const auto accum=[](W sum,W v,W& comp){
            const W t=sum+v;
            comp += std::abs(sum)>=std::abs(v)?(sum-t)+v:(v-t)+sum;
            return t;
        };
        W cr=correction[i].real(),ci=correction[i].imag();
        r[i]=Z(accum(r[i].real(),term.real(),cr),accum(r[i].imag(),term.imag(),ci));
        correction[i]=Z(cr,ci);
    };
    a.mass.for_each_nonzero([&](size_t i,size_t j,double m){
        const W re=std::fma(-static_cast<W>(k2lo),static_cast<W>(m),
            std::fma(-static_cast<W>(k2hi),static_cast<W>(m),static_cast<W>(a.stiffness.at(i,j))));
        const W loss=static_cast<W>(p.loss_tangent)*
            std::fma(static_cast<W>(k2lo),static_cast<W>(m),static_cast<W>(k2hi)*m);
        add(i,-Z(re,-loss)*x[j]);
    });
    a.stiffness.for_each_nonzero([&](size_t i,size_t j,double v){
        if(a.mass.at(i,j)==0.)add(i,-static_cast<W>(v)*x[j]);
    });
    W r2=0.,upper2=0.;
    for(size_t i=0;i<n;++i){r[i]+=correction[i];r2+=sq(r[i]);upper2+=sq(r[i])/d[i];}
    ClosedMaxwellErrorBound3D out;
    out.minimum_mass_diagonal_lower=narrow(dmin);
    out.residual_euclidean=narrow(std::sqrt(r2));
    out.residual_mass_dual_upper_diagonal=narrow(std::sqrt(upper2));
    W lower2=0.;
    if(o.maximum_mass_cg_steps&&r2>0){
        std::vector<double> rr(n),ri(n);
        for(size_t i=0;i<n;++i){rr[i]=static_cast<double>(r[i].real());ri[i]=static_cast<double>(r[i].imag());
            if(!finite(rr[i])||!finite(ri[i]))throw std::overflow_error("Mass CG RHS exceeds numerical range");}
        linalg::SolverOptions opt;opt.max_iterations=o.maximum_mass_cg_steps;opt.relative_tolerance=1e-12;
        opt.absolute_tolerance=0.;opt.preconditioner=linalg::PreconditionerType::Jacobi;
        const auto re=linalg::solve_conjugate_gradient(a.mass,rr,opt),im=linalg::solve_conjugate_gradient(a.mass,ri,opt);
        out.real_mass_iterations=re.iterations;out.imag_mass_iterations=im.iterations;
        std::vector<Z> z(n);
        for(size_t i=0;i<n;++i)z[i]=Z(re.solution[i],im.solution[i]);
        const auto mz=action(a.mass,z);
        W linear=0.,quad=0.,rem=0.;
        for(size_t i=0;i<n;++i){linear+=std::real(std::conj(r[i])*z[i]);quad+=std::real(std::conj(z[i])*mz[i]);rem+=sq(r[i]-mz[i])/d[i];}
        // Exact identity r^H M^-1 r = 2 Re(r^H z)-z^H M z
        // + (r-Mz)^H M^-1 (r-Mz). Does not depend on CG convergence.
        const W v=2*linear-quad;
        // Numerical safety allowance, conservative on tested ranges but
        // deliberately not a rigorous floating-point interval enclosure.
        const W slack=256*std::numeric_limits<W>::epsilon()*(std::abs(2*linear)+std::abs(quad)+rem+upper2);
        lower2=std::max(0.L,v-slack);
        const W refined=v+rem+slack;
        if(!std::isfinite(refined)||refined<lower2)throw std::runtime_error("Invalid refined Maxwell mass dual estimate");
        upper2=std::min(upper2,refined);
        if(lower2>upper2)throw std::runtime_error("Inconsistent Maxwell mass dual enclosure");
    }
    const W q=std::sqrt(upper2);
    out.residual_mass_dual_lower=narrow(std::sqrt(lower2));
    out.residual_mass_dual_upper=narrow(q);
    out.weighted_electric_l2_error_upper=narrow(q/beta);
    out.coefficient_error_upper=narrow(q/(beta*std::sqrt(dmin)));
    // Generalized eigenvalues lambda >= 0. Max of
    // sqrt(lambda+k²)/|lambda-k²-i beta| occurs at
    // lambda/k² = sqrt(4+tau²)-1. Stable t-1 = tau²/(sqrt(4+tau²)+2).
    const W tau=p.loss_tangent;
    const W s=std::hypot(2.L,tau);
    const W delta=tau*(tau/(s+2));
    const W gain=std::sqrt(s)/(std::sqrt(k2)*std::hypot(delta,tau));
    out.weighted_curl_plus_mass_error_upper=narrow(q*gain);
    return out;
}
}
