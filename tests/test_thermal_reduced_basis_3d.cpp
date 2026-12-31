#include "test_framework.hpp"
#include "toxal/physics/thermal_reduced_basis_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::physics;
namespace {
ThermalAffineCoupon3D coupon(){
    ThermalAffineCoupon3D c;
    auto m=toxal::fem::make_box_mesh_3d(0,1,0,.5,0,.5,4,2,2);
    c.mesh=m.mesh;
    for(std::size_t i=0;i<c.mesh.nodes.size();++i)
        if(c.mesh.nodes[i].x==0||c.mesh.nodes[i].x==1)c.fixed_nodes.push_back(i);
    c.conductivity_modes_W_m_K.emplace_back(c.mesh.elements.size(),1.);
    c.source_modes_W_m3.resize(2);
    for(auto e:c.mesh.elements){
        double x=0;for(auto i:e)x+=c.mesh.nodes[i].x/4;
        c.source_modes_W_m3[0].push_back(x<.5?1.:0.);
        c.source_modes_W_m3[1].push_back(x>=.5?1.:0.);
    }
    c.min_parameters={{.5},{0.,0.}};c.max_parameters={{3.},{2.,2.}};
    return c;
}
template<class F>bool rejects(F f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(thermal_reduced_basis_linear_exact_span_matches_native_full_fem) {
    auto c=coupon();
    const auto model=train_thermal_reduced_basis_3d(c,{{{1.},{1.,0.}},{{1.},{0.,1.}}});
    TOXAL_REQUIRE(model.rank()==2&&model.training_samples()==2);
    ThermalAffineParameters3D p{{2.3},{.7,1.6}};
    auto r=model.predict(p);
    TOXAL_REQUIRE(r.status==ThermalReducedStatus3D::Accepted);
    auto full=toxal::fem::solve_scalar_diffusion_3d(make_affine_thermal_rise_problem_3d(c,p));
    TOXAL_REQUIRE(full.linear_solver.converged&&r.trial_temperature_rise_K.size()==full.values.size());
    for(std::size_t i=0;i<full.values.size();++i)
        TOXAL_REQUIRE_NEAR(r.trial_temperature_rise_K[i],full.values[i],1e-9);
    TOXAL_REQUIRE(r.residual_norm_W<1e-9);
    const auto balance=toxal::fem::evaluate_diffusion_energy_balance_3d(make_affine_thermal_rise_problem_3d(c,p),r.trial_temperature_rise_K);
    TOXAL_REQUIRE_NEAR(r.generated_heat_W,balance.generated_heat,1e-12);
    TOXAL_REQUIRE_NEAR(r.constraint_outward_heat_W,balance.constraint_outward_heat,1e-9);
    TOXAL_REQUIRE_NEAR(r.galerkin_energy_defect_W_K,0.,1e-12);
}
TOXAL_TEST(thermal_reduced_basis_rejects_domain_and_undertrained_residual) {
    auto c=coupon();
    const auto model=train_thermal_reduced_basis_3d(c,{{{1.},{1.,0.}}});
    const auto out=model.predict({{3.1},{1.,0.}});
    TOXAL_REQUIRE(out.status==ThermalReducedStatus3D::OutOfDomain&&out.trial_temperature_rise_K.empty());
    const auto bad=model.predict({{1.},{0.,1.}});
    TOXAL_REQUIRE(bad.status==ThermalReducedStatus3D::ResidualTooLarge&&bad.residual_norm_W>bad.residual_limit_W);
    TOXAL_REQUIRE(!bad.trial_temperature_rise_K.empty());
    const auto zero=model.predict({{1.},{0.,0.}});
    TOXAL_REQUIRE(zero.status==ThermalReducedStatus3D::Accepted&&zero.residual_norm_W==0.);
}
TOXAL_TEST(thermal_reduced_basis_validates_parameters_and_rank_limits) {
    auto c=coupon();
    TOXAL_REQUIRE(rejects([&]{(void)train_thermal_reduced_basis_3d(c,{{{1.},{0.,0.}}});}));
    TOXAL_REQUIRE(rejects([&]{(void)train_thermal_reduced_basis_3d(c,{{{3.5},{1.,0.}}});}));
    auto bad=c;bad.min_parameters.conductivity_weights[0]=0.;
    TOXAL_REQUIRE(rejects([&]{(void)train_thermal_reduced_basis_3d(bad,{{{1.},{1.,0.}}});}));
    bad=c;bad.fixed_nodes.push_back(bad.fixed_nodes.front());
    TOXAL_REQUIRE(rejects([&]{(void)train_thermal_reduced_basis_3d(bad,{{{1.},{1.,0.}}});}));
    const auto model=train_thermal_reduced_basis_3d(c,{{{1.},{1.,0.}},{{1.},{1.,0.}}});
    TOXAL_REQUIRE(model.rank()==1&&model.training_samples()==2);
    TOXAL_REQUIRE(rejects([&]{(void)model.predict({{std::numeric_limits<double>::quiet_NaN()},{1.,0.}});}));
    ThermalReducedPredictionOptions3D o;o.relative_residual_tolerance=-1;
    TOXAL_REQUIRE(rejects([&]{(void)model.predict({{1.},{1.,0.}},o);}));
}
