#include "test_framework.hpp"
#include "toxal/fvm/steady_scalar_transport_1d.hpp"
#include <algorithm>
#include <limits>

namespace {
using namespace toxal::fvm;
const auto schemes={ScalarTransportFlux1D::Upwind,ScalarTransportFlux1D::ExponentialFitted};
}
TOXAL_TEST(scalar_transport_diffusion_limit_and_flux_units) {
    for (auto scheme:schemes) {
        const auto r=solve_steady_scalar_transport_1d({8,2,0,3,.2,.8,scheme});
        for(std::size_t i=0;i<8;++i)
            TOXAL_REQUIRE_NEAR(r.concentration[i],.2+.6*(static_cast<double>(i)+.5)/8,1e-15);
        TOXAL_REQUIRE(r.face_flux_m_s.size()==9);
        for(double f:r.face_flux_m_s)TOXAL_REQUIRE_NEAR(f,-.9,2e-15);
        TOXAL_REQUIRE(r.max_cell_balance_defect_m_s<5e-15);
    }
}
TOXAL_TEST(scalar_transport_high_peclet_fitted_exact_at_center_central_negative) {
    // Standard nodal centered equation at x=.5, h=.5, a=8,D=1,
    // has diagonal 8 and upper coefficient +4: prescribed c(1)=1,
    // c(0)=0 results in -4/8, violating the maximum principle.
    constexpr double centered=-.5;
    const double exact=1/(1+std::exp(4.));
    const auto fitted=solve_steady_scalar_transport_1d({1,1,8,1,0,1});
    TOXAL_REQUIRE(centered<0);
    TOXAL_REQUIRE_NEAR(fitted.concentration.at(0),exact,1e-16);
    const auto upwind=solve_steady_scalar_transport_1d(
        {1,1,8,1,0,1,ScalarTransportFlux1D::Upwind});
    TOXAL_REQUIRE_NEAR(upwind.concentration.at(0),1./6.,1e-16);
    TOXAL_REQUIRE(upwind.max_cell_balance_defect_m_s<1e-15);
}
TOXAL_TEST(scalar_transport_reversed_velocity_reflects_solution_and_flux) {
    for(auto scheme:schemes)for(double pe:{1e-10,.1,8.,1000.}) {
        const auto a=solve_steady_scalar_transport_1d({17,1,pe,1,.1,.7,scheme});
        const auto b=solve_steady_scalar_transport_1d({17,1,-pe,1,.7,.1,scheme});
        for(std::size_t i=0;i<17;++i) {
            TOXAL_REQUIRE_NEAR(a.concentration[i],b.concentration[16-i],0);
            TOXAL_REQUIRE(a.concentration[i]>=.1 && a.concentration[i]<=.7);
        }
        for(std::size_t j=0;j<18;++j)
            TOXAL_REQUIRE_NEAR(a.face_flux_m_s[j],-b.face_flux_m_s[17-j],0);
        TOXAL_REQUIRE(a.max_cell_balance_defect_m_s<1e-12);
    }
}
TOXAL_TEST(scalar_transport_upwind_refines_and_fitted_recovers_boundary_layer) {
    double previous=1;
    for(std::size_t n:{8u,16u,32u,64u}) {
        const auto up=solve_steady_scalar_transport_1d({n,1,10,1,0,1,ScalarTransportFlux1D::Upwind});
        const auto fit=solve_steady_scalar_transport_1d({n,1,10,1,0,1});
        double error=0;
        for(std::size_t i=0;i<n;++i) {
            const double x=(static_cast<double>(i)+.5)/static_cast<double>(n);
            const double exact=std::expm1(10*x)/std::expm1(10.);
            error=std::max(error,std::abs(up.concentration[i]-exact));
            TOXAL_REQUIRE_NEAR(fit.concentration[i],exact,2e-15);
        }
        TOXAL_REQUIRE(error<previous);
        previous=error;
    }
    TOXAL_REQUIRE(previous<.04);
}
TOXAL_TEST(scalar_transport_rejects_invalid_domain_and_bounded_work) {
    const SteadyScalarTransport1DProblem valid{2,1,1,1,0,1};
    auto reject=[](auto p){
        bool failed=false;
        try {(void)solve_steady_scalar_transport_1d(p);}
        catch(const std::invalid_argument&){failed=true;}
        TOXAL_REQUIRE(failed);
    };
    auto bad=valid;bad.cells=0;reject(bad);
    bad=valid;bad.cells=1000001;reject(bad);
    bad=valid;bad.length_m=-1;reject(bad);
    bad=valid;bad.diffusivity_m2_s=0;reject(bad);
    bad=valid;bad.velocity_m_s=std::numeric_limits<double>::infinity();reject(bad);
    bad=valid;bad.left_concentration=-1;reject(bad);
    bad=valid;bad.right_concentration=2;reject(bad);
    bad=valid;bad.flux=static_cast<ScalarTransportFlux1D>(42);reject(bad);
}
