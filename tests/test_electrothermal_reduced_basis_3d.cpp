#include "test_framework.hpp"
#include "electrothermal_reduced_fixture.hpp"
#include <algorithm>
#include <cmath>
using namespace electrothermal_reduced_fixture;
namespace {
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(electrothermal_reduced_heldout_full_dual_residual_and_joule_projection) {
    const auto p=coupon(4,true);const auto o=options();
    const auto r=train_electrothermal_reduced_basis_3d(p,training(),o);
    TOXAL_REQUIRE(r.electrical_rank()<=8&&r.thermal_rank()<=16&&r.training_samples()==24);
    for(unsigned i=0;i<6;++i){
        const auto q=heldout_point(i);
        const auto a=r.predict(q);
        TOXAL_REQUIRE(a.status==ElectrothermalReducedStatus3D::Accepted);
        TOXAL_REQUIRE(a.electrical_residual_A<=a.electrical_limit_A&&a.thermal_residual_W<=a.thermal_limit_W);
        TOXAL_REQUIRE(a.joule_projection_relative_defect<1e-12);
        const auto full=solve_one_way_electrothermal_3d(make_affine_electrothermal_problem_3d(p,q),o.electrical_solver,o.thermal_solver);
        for(std::size_t j=0;j<p.mesh.nodes.size();++j){
            TOXAL_REQUIRE_NEAR(a.trial_voltage_V[j],full.electrical_solution.values[j],1e-6);
            TOXAL_REQUIRE_NEAR(a.trial_temperature_rise_K[j],full.thermal_solution.values[j],2e-4);
        }
        TOXAL_REQUIRE_NEAR(a.joule_power_W,full.total_joule_power_watts,1e-8);
        TOXAL_REQUIRE_NEAR(a.terminal_input_power_W,a.joule_power_W,1e-8);
    }
}
TOXAL_TEST(electrothermal_reduced_quadratic_drive_scaling_and_zero_load) {
    const auto p=coupon(3);const auto r=train_electrothermal_reduced_basis_3d(p,training(),options());
    auto q=heldout_point(2);q.base_heat_weights={0.,0.};q.drive_voltage_V=1.;
    const auto a=r.predict(q);q.drive_voltage_V=.5;const auto b=r.predict(q);
    TOXAL_REQUIRE(!a.trial_temperature_rise_K.empty()&&!b.trial_temperature_rise_K.empty());
    for(std::size_t i=0;i<p.mesh.nodes.size();++i){
        TOXAL_REQUIRE_NEAR(b.trial_voltage_V[i],.5*a.trial_voltage_V[i],1e-14);
        TOXAL_REQUIRE_NEAR(b.trial_temperature_rise_K[i],.25*a.trial_temperature_rise_K[i],1e-13);
    }
    TOXAL_REQUIRE_NEAR(b.joule_power_W,.25*a.joule_power_W,1e-14);
    q.drive_voltage_V=0.;const auto z=r.predict(q);
    TOXAL_REQUIRE(z.status==ElectrothermalReducedStatus3D::Accepted);
    TOXAL_REQUIRE_NEAR(z.joule_power_W,0.,0.);TOXAL_REQUIRE_NEAR(z.thermal_generated_W,0.,0.);
    for(double v:z.trial_voltage_V)TOXAL_REQUIRE_NEAR(v,0.,0.);
    for(double v:z.trial_temperature_rise_K)TOXAL_REQUIRE_NEAR(v,0.,0.);
}
TOXAL_TEST(electrothermal_reduced_rejects_low_rank_and_out_of_domain) {
    auto p=coupon(3);auto r=train_electrothermal_reduced_basis_3d(p,training(10),options(1,1));
    ElectrothermalReducedPredictionOptions3D strict;
    strict.relative_electrical_residual_tolerance=strict.relative_thermal_residual_tolerance=1e-6;
    auto q=heldout_point(7);const auto a=r.predict(q,strict);
    TOXAL_REQUIRE(a.status==ElectrothermalReducedStatus3D::ResidualTooLarge);
    TOXAL_REQUIRE(!a.trial_voltage_V.empty()&&!a.trial_temperature_rise_K.empty());
    TOXAL_REQUIRE(a.electrical_residual_A>a.electrical_limit_A||a.thermal_residual_W>a.thermal_limit_W);
    q.drive_voltage_V=1.1;const auto out=r.predict(q);
    TOXAL_REQUIRE(out.status==ElectrothermalReducedStatus3D::OutOfDomain&&out.trial_voltage_V.empty()&&out.trial_temperature_rise_K.empty());
    q=heldout_point(7);q.base_heat_weights.pop_back();TOXAL_REQUIRE(rejects([&]{(void)r.predict(q);}));
    p.electrical_modes_S_m[0][0]=-1.;TOXAL_REQUIRE(rejects([&]{(void)train_electrothermal_reduced_basis_3d(p,training(),options());}));
}
