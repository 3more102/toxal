#include "test_framework.hpp"
#include "toxal/fvm/periodic_velocity_projection_2d.hpp"
#include <algorithm>
#include <numbers>
#include <limits>
#include <numeric>

namespace {
using namespace toxal::fvm;
PeriodicVelocityProjection2DProblem grid(std::size_t nx,std::size_t ny){
    return {nx,ny,1.,1.4,std::vector<double>(nx*ny),std::vector<double>(nx*ny)};
}
void gradient_add(PeriodicVelocityProjection2DProblem& p,const std::vector<double>& phi){
    const auto nx=p.nx,ny=p.ny;const double hx=p.width_m/static_cast<double>(nx),hy=p.height_m/static_cast<double>(ny);
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto k=i+nx*j,e=(i+1)%nx+nx*j,t=i+nx*((j+1)%ny);
        p.x_velocity_m_s[k]+=(phi[e]-phi[k])/hx;
        p.y_velocity_m_s[k]+=(phi[t]-phi[k])/hy;
    }
}
}
TOXAL_TEST(periodic_projection_constant_field_and_zero_mean_gauge) {
    auto p=grid(7,9);p.x_velocity_m_s.assign(63,1.25);p.y_velocity_m_s.assign(63,-.75);
    const auto r=project_periodic_velocity_2d(p);
    for(auto u:r.x_velocity_m_s)TOXAL_REQUIRE_NEAR(u,1.25,2e-15);
    for(auto v:r.y_velocity_m_s)TOXAL_REQUIRE_NEAR(v,-.75,2e-15);
    for(auto ph:r.potential_m2_s)TOXAL_REQUIRE_NEAR(ph,0,2e-15);
    TOXAL_REQUIRE_NEAR(r.divergence_before_rms_s_inv,0,0);
    TOXAL_REQUIRE_NEAR(r.divergence_after_rms_s_inv,0,1e-14);
    TOXAL_REQUIRE_NEAR(r.energy_before,r.energy_after,1e-14);
}
TOXAL_TEST(periodic_projection_compatible_gradient_only_recovers_potential) {
    using std::numbers::pi;
    auto p=grid(8,11);std::vector<double> phi(88);
    for(std::size_t j=0;j<p.ny;++j)for(std::size_t i=0;i<p.nx;++i)
        phi[i+p.nx*j]=std::sin(2*pi*static_cast<double>(i)/8)*
            std::cos(4*pi*static_cast<double>(j)/11);
    gradient_add(p,phi);const auto r=project_periodic_velocity_2d(p);
    const double mean=std::accumulate(phi.begin(),phi.end(),0.)/88;
    for(std::size_t i=0;i<88;++i){
        TOXAL_REQUIRE_NEAR(r.x_velocity_m_s[i],0,1e-14);
        TOXAL_REQUIRE_NEAR(r.y_velocity_m_s[i],0,1e-14);
        TOXAL_REQUIRE_NEAR(r.potential_m2_s[i],phi[i]-mean,1e-14);
    }
    TOXAL_REQUIRE(r.divergence_before_rms_s_inv>1);
    TOXAL_REQUIRE(r.divergence_after_rms_s_inv<1e-13);
    TOXAL_REQUIRE(r.max_gradient_consistency_m_s<1e-13);
}
TOXAL_TEST(periodic_projection_manufactured_streamfunction_plus_gradient_and_idempotence) {
    auto p=grid(9,13);const auto nx=p.nx,ny=p.ny;
    const double hx=p.width_m/static_cast<double>(nx),hy=p.height_m/static_cast<double>(ny);
    std::vector<double> psi(nx*ny),phi(nx*ny);
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto k=i+nx*j;
        const double x=2*std::numbers::pi*static_cast<double>(i)/static_cast<double>(nx);
        const double y=2*std::numbers::pi*static_cast<double>(j)/static_cast<double>(ny);
        psi[k]=.02*std::sin(x+2*y);phi[k]=.03*std::cos(3*x-y);
    }
    for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto k=i+nx*j,w=(i+nx-1)%nx+nx*j,s=i+nx*((j+ny-1)%ny);
        p.x_velocity_m_s[k]=.4+(psi[k]-psi[s])/hy;
        p.y_velocity_m_s[k]=-.2-(psi[k]-psi[w])/hx;
    }
    const auto expected_u=p.x_velocity_m_s,expected_v=p.y_velocity_m_s;
    gradient_add(p,phi);auto r=project_periodic_velocity_2d(p);
    for(std::size_t k=0;k<phi.size();++k){
        TOXAL_REQUIRE_NEAR(r.x_velocity_m_s[k],expected_u[k],1e-14);
        TOXAL_REQUIRE_NEAR(r.y_velocity_m_s[k],expected_v[k],1e-14);
    }
    TOXAL_REQUIRE(r.divergence_after_rms_s_inv<1e-13);
    TOXAL_REQUIRE(r.energy_after<r.energy_before);
    TOXAL_REQUIRE_NEAR(r.orthogonality_defect,0,1e-14);
    TOXAL_REQUIRE_NEAR(r.energy_balance_defect,0,1e-14);
    TOXAL_REQUIRE_NEAR(r.x_mean_drift_m_s,0,1e-15);
    TOXAL_REQUIRE_NEAR(r.y_mean_drift_m_s,0,1e-15);
    p.x_velocity_m_s=r.x_velocity_m_s;p.y_velocity_m_s=r.y_velocity_m_s;
    const auto r2=project_periodic_velocity_2d(p);
    for(std::size_t k=0;k<phi.size();++k){
        TOXAL_REQUIRE_NEAR(r2.x_velocity_m_s[k],r.x_velocity_m_s[k],1e-14);
        TOXAL_REQUIRE_NEAR(r2.y_velocity_m_s[k],r.y_velocity_m_s[k],1e-14);
    }
}
TOXAL_TEST(periodic_projection_axis_transpose_and_two_cell_periodic_seams) {
    auto p=grid(2,5);
    for(std::size_t k=0;k<10;++k){
        p.x_velocity_m_s[k]=static_cast<double>(k%3)-1.;
        p.y_velocity_m_s[k]=static_cast<double>(k%4)-1.5;
    }
    const auto a=project_periodic_velocity_2d(p);
    auto q=grid(5,2);q.width_m=p.height_m;q.height_m=p.width_m;
    for(std::size_t j=0;j<p.ny;++j)for(std::size_t i=0;i<p.nx;++i){
        const auto k=i+p.nx*j,t=j+q.nx*i;
        q.x_velocity_m_s[t]=p.y_velocity_m_s[k];q.y_velocity_m_s[t]=p.x_velocity_m_s[k];
    }
    const auto b=project_periodic_velocity_2d(q);
    for(std::size_t j=0;j<p.ny;++j)for(std::size_t i=0;i<p.nx;++i){
        const auto k=i+p.nx*j,t=j+q.nx*i;
        TOXAL_REQUIRE_NEAR(a.x_velocity_m_s[k],b.y_velocity_m_s[t],1e-14);
        TOXAL_REQUIRE_NEAR(a.y_velocity_m_s[k],b.x_velocity_m_s[t],1e-14);
        TOXAL_REQUIRE_NEAR(a.potential_m2_s[k],b.potential_m2_s[t],1e-14);
    }
}
TOXAL_TEST(periodic_projection_rejects_work_condition_and_bad_fields) {
    auto reject=[](auto p){
        bool rejected=false;try{(void)project_periodic_velocity_2d(p);}
        catch(const std::invalid_argument&){rejected=true;}catch(const std::range_error&){rejected=true;}
        TOXAL_REQUIRE(rejected);
    };
    auto p=grid(5,7);p.max_transform_terms=1;reject(p);
    p=grid(5,7);p.max_condition_number=1;reject(p);
    p=grid(5,7);p.width_m=0;reject(p);
    p=grid(5,7);p.y_velocity_m_s.pop_back();reject(p);
    p=grid(5,7);p.x_velocity_m_s[0]=std::numeric_limits<double>::quiet_NaN();reject(p);
}
