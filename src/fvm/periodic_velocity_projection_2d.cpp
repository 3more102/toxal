#include "toxal/fvm/periodic_velocity_projection_2d.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

namespace toxal::fvm {
namespace {
using W=long double;using C=std::complex<W>;
constexpr W pi=std::numbers::pi_v<W>;
double narrow(W x) {
    const double y=static_cast<double>(x);
    if(!std::isfinite(x)||!std::isfinite(y))
        throw std::range_error("Periodic projection output outside binary64 range.");
    return y;
}
std::vector<C> roots(std::size_t n) {
    std::vector<C> r(n);r[0]={1,0};
    for(std::size_t k=1;k<=n/2;++k){
        const W angle=2*pi*static_cast<W>(k)/n;
        C z{std::cos(angle),-std::sin(angle)};
        if(2*k==n)z={-1,0};
        if(4*k==n)z={0,-1};
        r[k]=z;if(n-k!=k)r[n-k]=std::conj(z);
    }
    return r;
}
// Separable, dense direct DFT. The only complex storage is O(nx*ny).
std::vector<C> transform(const std::vector<C>& in,std::size_t nx,std::size_t ny,
    const std::vector<C>& rx,const std::vector<C>& ry,bool inverse) {
    std::vector<C> temp(in.size()),out(in.size());
    const auto factor=[&](C root){return inverse?std::conj(root):root;};
    for(std::size_t j=0;j<ny;++j)for(std::size_t k=0;k<nx;++k){
        C s{};
        for(std::size_t i=0;i<nx;++i)s+=in[i+nx*j]*factor(rx[(k*i)%nx]);
        temp[k+nx*j]=inverse?s/static_cast<W>(nx):s;
    }
    for(std::size_t i=0;i<nx;++i)for(std::size_t k=0;k<ny;++k){
        C s{};
        for(std::size_t j=0;j<ny;++j)s+=temp[i+nx*j]*factor(ry[(k*j)%ny]);
        out[i+nx*k]=inverse?s/static_cast<W>(ny):s;
    }
    return out;
}
// Compatible forward-face gradient symbol, stable real part near zero.
C gradient(std::size_t k,std::size_t n,W h) {
    if(!k)return {};
    const W m=k<=n/2?static_cast<W>(k):-static_cast<W>(n-k);
    const W a=pi*m/n,s=std::sin(a);
    const W imag=2*k==n?0:std::sin(2*a);
    return {-2*s*s/h,imag/h};
}
} // namespace

PeriodicVelocityProjection2DResult project_periodic_velocity_2d(
    const PeriodicVelocityProjection2DProblem& p) {
    const auto nx=p.nx,ny=p.ny;
    if(nx<2||ny<2||nx>512||ny>512||!p.max_transform_terms||
       p.max_transform_terms>100000000||
       !std::isfinite(p.width_m)||!(p.width_m>0)||
       !std::isfinite(p.height_m)||!(p.height_m>0)||
       !std::isfinite(p.max_condition_number)||p.max_condition_number<1)
        throw std::invalid_argument("Invalid periodic projection grid/limits.");
    const auto n=nx*ny,work=5*n*(nx+ny);
    const auto valid=[n](const auto& v){return v.size()==n&&
        std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});};
    if(!valid(p.x_velocity_m_s)||!valid(p.y_velocity_m_s))
        throw std::invalid_argument("Invalid periodic projection velocity fields.");
    if(work>p.max_transform_terms)throw std::range_error("Periodic projection DFT work cap exceeded.");
    const W hx=static_cast<W>(p.width_m)/nx,hy=static_cast<W>(p.height_m)/ny,area=hx*hy;
    if(!(area>0)||!std::isfinite(area))
        throw std::range_error("Periodic projection cell area outside working range.");
    std::vector<C> gx(nx),gy(ny);
    for(std::size_t i=0;i<nx;++i)gx[i]=gradient(i,nx,hx);
    for(std::size_t j=0;j<ny;++j)gy[j]=gradient(j,ny,hy);
    W floor=0,ceiling=0;
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        if(!i&&!j)continue;
        const W lambda=std::norm(gx[i])+std::norm(gy[j]);
        if(!(lambda>0)||!std::isfinite(lambda))
            throw std::range_error("Periodic projection nonzero eigenvalue outside working range.");
        floor=floor?std::min(floor,lambda):lambda;ceiling=std::max(ceiling,lambda);
    }
    const W condition=ceiling/floor;
    if(!std::isfinite(condition)||condition>p.max_condition_number)
        throw std::range_error("Periodic projection conditioning cap exceeded.");

    const auto rx=roots(nx),ry=roots(ny);
    std::vector<C> u(n),v(n);
    for(std::size_t k=0;k<n;++k){u[k]=p.x_velocity_m_s[k];v[k]=p.y_velocity_m_s[k];}
    u=transform(u,nx,ny,rx,ry,false);v=transform(v,nx,ny,rx,ry,false);
    std::vector<C> potential(n);
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        if(!i&&!j)continue; // preserve mean velocity, choose exactly zero pressure mode
        const auto k=i+nx*j;
        // D=-G*, so D G=-lambda. Solve discrete D G phi = D velocity.
        const W lambda=std::norm(gx[i])+std::norm(gy[j]);
        const C phi=(std::conj(gx[i])*u[k]+std::conj(gy[j])*v[k])/lambda;
        potential[k]=phi;u[k]-=gx[i]*phi;v[k]-=gy[j]*phi;
    }
    u=transform(u,nx,ny,rx,ry,true);v=transform(v,nx,ny,rx,ry,true);
    potential=transform(potential,nx,ny,rx,ry,true);
    PeriodicVelocityProjection2DResult out;
    out.transform_terms=work;out.laplacian_condition_number=narrow(condition);
    out.x_velocity_m_s.resize(n);out.y_velocity_m_s.resize(n);out.potential_m2_s.resize(n);
    for(std::size_t k=0;k<n;++k){
        if(!std::isfinite(u[k].imag())||!std::isfinite(v[k].imag())||!std::isfinite(potential[k].imag()))
            throw std::range_error("Periodic projection nonfinite Fourier reconstruction.");
        out.x_velocity_m_s[k]=narrow(u[k].real());out.y_velocity_m_s[k]=narrow(v[k].real());
        out.potential_m2_s[k]=narrow(potential[k].real());
    }
    W db=0,da=0,dmax=0,su=0,sv=0,sp=0,eb=0,ea=0,ec=0,cross=0,gmax=0;
    const auto& ub=p.x_velocity_m_s;const auto& vb=p.y_velocity_m_s;
    const auto& ua=out.x_velocity_m_s;const auto& va=out.y_velocity_m_s;const auto& ph=out.potential_m2_s;
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto k=i+nx*j,w=(i+nx-1)%nx+nx*j,s=i+nx*((j+ny-1)%ny);
        const auto e=(i+1)%nx+nx*j,t=i+nx*((j+1)%ny);
        const W d0=(static_cast<W>(ub[k])-ub[w])/hx+(static_cast<W>(vb[k])-vb[s])/hy;
        const W d1=(static_cast<W>(ua[k])-ua[w])/hx+(static_cast<W>(va[k])-va[s])/hy;
        db=std::hypot(db,d0);da=std::hypot(da,d1);dmax=std::max(dmax,std::abs(d1));
        const W du=static_cast<W>(ub[k])-ua[k],dv=static_cast<W>(vb[k])-va[k];
        su-=du;sv-=dv;sp+=ph[k];
        eb+=static_cast<W>(ub[k])*ub[k]+static_cast<W>(vb[k])*vb[k];
        ea+=static_cast<W>(ua[k])*ua[k]+static_cast<W>(va[k])*va[k];
        ec+=du*du+dv*dv;
        cross+=static_cast<W>(ua[k])*du+static_cast<W>(va[k])*dv;
        gmax=std::max({gmax,std::abs(du-(static_cast<W>(ph[e])-ph[k])/hx),
            std::abs(dv-(static_cast<W>(ph[t])-ph[k])/hy)});
    }
    out.divergence_before_rms_s_inv=narrow(db/std::sqrt(static_cast<W>(n)));
    out.divergence_after_rms_s_inv=narrow(da/std::sqrt(static_cast<W>(n)));
    out.divergence_after_max_s_inv=narrow(dmax);
    out.x_mean_drift_m_s=narrow(su/n);out.y_mean_drift_m_s=narrow(sv/n);out.potential_mean_m2_s=narrow(sp/n);
    out.energy_before=narrow(eb*area/2);out.energy_after=narrow(ea*area/2);out.correction_energy=narrow(ec*area/2);
    out.orthogonality_defect=narrow(cross*area);
    out.energy_balance_defect=narrow((eb-ea-ec)*area/2);
    out.max_gradient_consistency_m_s=narrow(gmax);
    return out;
}
} // namespace toxal::fvm
