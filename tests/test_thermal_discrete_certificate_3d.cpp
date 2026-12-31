#include "test_framework.hpp"
#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <cmath>
#include <cfenv>
#include <limits>
#include <stdexcept>
using namespace toxal::physics;
namespace {
ThermalAffineCoupon3D tet(){
    ThermalAffineCoupon3D c;c.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    c.fixed_nodes={0,1,2};c.conductivity_modes_W_m_K={{1}};c.source_modes_W_m3={{4}};
    c.min_parameters={{1},{0}};c.max_parameters={{2},{1}};
    return c;
}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(thermal_certificate_exact_single_tet_bounds_discrete_error){
    auto c=tet();ThermalAffineParameters3D p{{1},{1}};
    const std::vector<double> trial{0,0,0,.9};
    auto r=certify_thermal_trial_3d(c,p,trial,1.);
    TOXAL_REQUIRE(r.status==ThermalDiscreteCertificateStatus3D::WithinTolerance&&r.bounds.has_value());
    // Exact-real A33=1/6, b3=1/6, u3=1 for unit-coordinate tet.
    TOXAL_REQUIRE(r.bounds->coercivity_lower_W_per_K>0&&r.bounds->coercivity_lower_W_per_K<=1./6.);
    TOXAL_REQUIRE(r.bounds->residual_upper_W>=(1.-trial[3])/6.);
    TOXAL_REQUIRE(r.bounds->l2_temperature_error_upper_K>=1.-trial[3]);
    TOXAL_REQUIRE(r.bounds->energy_error_upper_sqrt_W_K>=(1.-trial[3])/std::sqrt(6.));
    auto tight=certify_thermal_trial_3d(c,p,trial,.01);
    TOXAL_REQUIRE(tight.status==ThermalDiscreteCertificateStatus3D::AboveTolerance&&tight.bounds.has_value());
    const auto exact=certify_thermal_trial_3d(c,p,std::vector<double>{0,0,0,1},1e-10);
    TOXAL_REQUIRE(exact.status==ThermalDiscreteCertificateStatus3D::WithinTolerance);
}
TOXAL_TEST(thermal_certificate_rejects_invalid_trial_or_parameters){
    auto c=tet();ThermalAffineParameters3D p{{1},{1}};
    TOXAL_REQUIRE(rejects([&]{(void)certify_thermal_trial_3d(c,p,std::vector<double>{0,0,0},1.);}));
    TOXAL_REQUIRE(rejects([&]{(void)certify_thermal_trial_3d(c,p,std::vector<double>{.1,0,0,1},1.);}));
    TOXAL_REQUIRE(rejects([&]{(void)certify_thermal_trial_3d(c,p,std::vector<double>{0,0,0,std::numeric_limits<double>::infinity()},1.);}));
    TOXAL_REQUIRE(rejects([&]{(void)certify_thermal_trial_3d(c,{{3},{1}},std::vector<double>{0,0,0,1},1.);}));
}
TOXAL_TEST(thermal_certificate_fails_closed_unanchored_component){
    auto c=tet();c.mesh.nodes.insert(c.mesh.nodes.end(),{{3,0,0},{4,0,0},{3,1,0},{3,0,1}});
    c.mesh.elements.push_back({4,5,6,7});c.conductivity_modes_W_m_K[0].push_back(1);c.source_modes_W_m3[0].push_back(4);
    auto r=certify_thermal_trial_3d(c,{{1},{1}},std::vector<double>(8),1.);
    TOXAL_REQUIRE(r.status==ThermalDiscreteCertificateStatus3D::Unavailable&&!r.bounds.has_value());
}
TOXAL_TEST(thermal_certificate_refuses_nonnearest_environment){
    auto c=tet();const int prior=std::fegetround();
    if(std::fesetround(FE_DOWNWARD)!=0)return;
    const auto r=certify_thermal_trial_3d(c,{{1},{1}},std::vector<double>{0,0,0,1},1.);
    std::fesetround(prior);
    TOXAL_REQUIRE(r.status==ThermalDiscreteCertificateStatus3D::Unavailable&&!r.bounds.has_value());
}
TOXAL_TEST(thermal_certificate_applies_to_actual_native_reduced_trial){
    auto c=tet();auto m=train_thermal_reduced_basis_3d(c,{{{1},{1}}});
    auto r=m.predict({{1.5},{.7}});
    TOXAL_REQUIRE(r.status==ThermalReducedStatus3D::Accepted);
    auto proof=certify_thermal_trial_3d(c,{{1.5},{.7}},r.trial_temperature_rise_K,1e-8);
    TOXAL_REQUIRE(proof.status==ThermalDiscreteCertificateStatus3D::WithinTolerance);
    TOXAL_REQUIRE(proof.bounds->l2_temperature_error_upper_K>=std::abs(.7/1.5-r.trial_temperature_rise_K[3]));
}
