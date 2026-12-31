#include "test_framework.hpp"
#include "toxal/fem/scalar_model_uncertainty_1d.hpp"
#include <array>
#include <limits>
#include <stdexcept>
using namespace toxal::fem;
TOXAL_TEST(scalar_model_uncertainty_constant_response_and_unused_models){
    std::array<ScalarModelScenario1D,2> s{{{0,0,2,0},{1,1,0,1}}};
    auto r=solve_scalar_model_uncertainty_1d(s,4);
    TOXAL_REQUIRE(r.complete);
    TOXAL_REQUIRE_NEAR(r.fine.mean,0,1e-12);
    TOXAL_REQUIRE_NEAR(r.fine.total_variance,0,1e-12);
    TOXAL_REQUIRE(r.fine_states[0].linear_evaluated);
    TOXAL_REQUIRE(!r.fine_states[0].nonlinear_evaluated);
    TOXAL_REQUIRE(!r.fine_states[1].nonlinear_evaluated);
}
TOXAL_TEST(scalar_model_uncertainty_correlated_shapley_not_independent_sobol){
    std::array<ScalarModelScenario1D,2> s{{{0,0,1,0},{2,1,3,0}}};
    auto r=solve_scalar_model_uncertainty_1d(s,8);
    TOXAL_REQUIRE(r.complete);
    TOXAL_REQUIRE_NEAR(r.fine.amplitude_shapley,r.fine.input_variance/2,1e-14);
    TOXAL_REQUIRE_NEAR(r.fine.boundary_shapley,r.fine.input_variance/2,1e-14);
    TOXAL_REQUIRE_NEAR(r.fine.conditional_model_variance,0,1e-14);
}
TOXAL_TEST(scalar_model_uncertainty_conditional_model_spread_and_mesh_change){
    std::array<ScalarModelScenario1D,1> s{{{3,1,7,.4}}};
    auto r=solve_scalar_model_uncertainty_1d(s,8);
    TOXAL_REQUIRE(r.complete);
    double d=r.fine_states[0].linear_mean-r.fine_states[0].nonlinear_mean;
    TOXAL_REQUIRE_NEAR(r.fine.total_variance,.24*d*d,1e-14);
    TOXAL_REQUIRE_NEAR(r.fine.input_variance,0,1e-14);
    TOXAL_REQUIRE(r.maximum_mesh_change>=r.rms_mesh_change);
    TOXAL_REQUIRE(r.rms_mesh_change>0);
}
TOXAL_TEST(scalar_model_uncertainty_nonconverged_fails_closed){
    std::array<ScalarModelScenario1D,1> s{{{3,1,1,1}}};
    toxal::nonlinear::NewtonOptions no;no.max_iterations=1;
    auto r=solve_scalar_model_uncertainty_1d(s,8,{},no);
    TOXAL_REQUIRE(!r.complete);
    TOXAL_REQUIRE(r.fine.mean==0);
}
TOXAL_TEST(scalar_model_uncertainty_rejects_invalid_distribution){
    std::array<ScalarModelScenario1D,2> s{{{0,0,1,0},{0,0,1,1}}};
    for(int i=0;i<5;++i){
        bool threw=false;
        try{(void)solve_scalar_model_uncertainty_1d(s,8);}catch(const std::invalid_argument&){threw=true;}
        TOXAL_REQUIRE(threw);
        if(i==0)s[1]={2,1,-1,1};
        if(i==1)s[1]={2,1,1,1.1};
        if(i==2){s[1]={2,1,0,0};s[0].weight=0;}
        if(i==3)s[1].weight=std::numeric_limits<double>::quiet_NaN();
    }
}
