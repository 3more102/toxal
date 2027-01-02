#include "test_framework.hpp"
#include "toxal/fvm/transient_scalar_transport_1d.hpp"
#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>

namespace {
using namespace toxal::fvm;
const auto methods={ScalarTransportTime1D::ForwardEuler,ScalarTransportTime1D::SSPRK2};
const auto fluxes={ScalarTransportFlux1D::Upwind,ScalarTransportFlux1D::ExponentialFitted};
TransientScalarTransport1DProblem base(){
    TransientScalarTransport1DProblem p;
    p.length_m=1;p.velocity_m_s=.3;p.diffusivity_m2_s=.02;p.duration_s=.2;
    p.initial_concentration.resize(32);
    for(std::size_t i=0;i<32;++i)
        p.initial_concentration[i]=.45+.35*std::cos(2*std::numbers::pi*static_cast<double>(i)/32.);
    return p;
}
}
TOXAL_TEST(transient_scalar_constant_field_and_wraparound_flux) {
    for(auto flux:fluxes)for(auto method:methods)for(double a:{-10.,0.,10.}){
        auto p=base();p.velocity_m_s=a;p.flux=flux;p.integrator=method;
        p.initial_concentration.assign(9,.5);
        auto r=solve_transient_scalar_transport_1d(p);
        TOXAL_REQUIRE(r.integrated_face_transport_m.size()==9);
        for(double x:r.concentration)TOXAL_REQUIRE_NEAR(x,.5,1e-15);
        for(double x:r.integrated_face_transport_m)TOXAL_REQUIRE_NEAR(x,p.duration_s*a*.5,1e-14);
        TOXAL_REQUIRE_NEAR(r.mass_drift_m,0,1e-15);
        TOXAL_REQUIRE_NEAR(r.max_cell_balance_defect_m,0,1e-15);
    }
}
TOXAL_TEST(transient_scalar_monotone_pulse_and_signed_ledger) {
    for(auto flux:fluxes)for(auto method:methods)for(double a:{-12.,12.}){
        auto p=base();p.velocity_m_s=a;p.flux=flux;p.integrator=method;p.max_cfl=1;
        std::fill(p.initial_concentration.begin(),p.initial_concentration.end(),0);
        p.initial_concentration[0]=1;
        auto r=solve_transient_scalar_transport_1d(p);
        TOXAL_REQUIRE(r.actual_cfl<=1);
        TOXAL_REQUIRE_NEAR(r.dt_s*static_cast<double>(r.steps),p.duration_s,1e-15);
        for(double x:r.concentration)TOXAL_REQUIRE(x>=0&&x<=1);
        TOXAL_REQUIRE_NEAR(r.final_integrated_concentration_m,1./32,2e-15);
        double audited=0;
        for(std::size_t i=0;i<32;++i){
            const double defect=(r.concentration[i]-p.initial_concentration[i])/32+
                r.integrated_face_transport_m[i]-r.integrated_face_transport_m[(i+31)%32];
            audited=std::max(audited,std::abs(defect));
        }
        TOXAL_REQUIRE_NEAR(audited,r.max_cell_balance_defect_m,1e-16);
        TOXAL_REQUIRE(audited<1e-14);
    }
}
TOXAL_TEST(transient_scalar_reverse_velocity_reflects_periodic_field) {
    for(auto flux:fluxes)for(auto method:methods){
        auto p=base();p.velocity_m_s=4;p.flux=flux;p.integrator=method;
        auto a=solve_transient_scalar_transport_1d(p);
        p.velocity_m_s=-p.velocity_m_s;
        std::reverse(p.initial_concentration.begin(),p.initial_concentration.end());
        auto b=solve_transient_scalar_transport_1d(p);
        TOXAL_REQUIRE(a.steps==b.steps);
        for(std::size_t i=0;i<32;++i){
            TOXAL_REQUIRE_NEAR(a.concentration[i],b.concentration[31-i],1e-15);
            TOXAL_REQUIRE_NEAR(a.integrated_face_transport_m[i],-b.integrated_face_transport_m[(62-i)%32],1e-15);
        }
    }
}
TOXAL_TEST(transient_scalar_time_order_against_periodic_fourier_eigenmode) {
    auto p=base();p.flux=ScalarTransportFlux1D::Upwind;
    const double h=1./32,a=p.velocity_m_s,k=p.diffusivity_m2_s/h;
    const double theta=2*std::numbers::pi/32;
    const double real=(a+2*k)*(std::cos(theta)-1)/h,imag=-a*std::sin(theta)/h;
    auto error=[&](const auto& r){
        double m=0;
        for(std::size_t i=0;i<32;++i){
            const double exact=.45+.35*std::exp(real*p.duration_s)*
                std::cos(theta*static_cast<double>(i)+imag*p.duration_s);
            m=std::max(m,std::abs(r.concentration[i]-exact));
        }
        return m;
    };
    for(auto method:methods){
        p.integrator=method;p.max_cfl=.8;const auto a0=solve_transient_scalar_transport_1d(p);
        p.max_cfl=.2;const auto a1=solve_transient_scalar_transport_1d(p);
        const double order=std::log(error(a0)/error(a1))/std::log(static_cast<double>(a1.steps)/static_cast<double>(a0.steps));
        TOXAL_REQUIRE(order>(method==ScalarTransportTime1D::SSPRK2?1.85:.85));
    }
}
TOXAL_TEST(transient_scalar_rejects_budget_invalid_input_and_cfl) {
    auto reject=[](auto p){
        bool invalid=false;
        try{(void)solve_transient_scalar_transport_1d(p);}
        catch(const std::invalid_argument&){invalid=true;}
        catch(const std::range_error&){invalid=true;}
        TOXAL_REQUIRE(invalid);
    };
    auto p=base();p.max_cfl=1.1;reject(p);
    p=base();p.max_steps=1;reject(p);
    p=base();p.max_stage_cell_updates=31;reject(p);
    p=base();p.initial_concentration[0]=-1;reject(p);
    p=base();p.initial_concentration[0]=std::numeric_limits<double>::quiet_NaN();reject(p);
    p=base();p.diffusivity_m2_s=0;reject(p);
    p=base();p.duration_s=0;reject(p);
}
