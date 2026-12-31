#include "test_framework.hpp"
#include "toxal/physics/thermoelastic_3d.hpp"
#include <algorithm>
#include <limits>

using namespace toxal;
namespace {
physics::Thermoelastic3DProblem sample() {
    physics::Thermoelastic3DProblem p;
    p.thermal.mesh = fem::make_box_mesh_3d(0, .02, 0, .005, 0, .005, 4, 1, 1).mesh;
    p.mechanical.mesh = p.thermal.mesh;
    const auto n = p.thermal.mesh.elements.size();
    p.thermal.cell_diffusivity.assign(n,2);
    p.mechanical.cell_materials.assign(n,{2e9,.25});
    p.mechanical.cell_thermal_expansion_per_kelvin.assign(n,1e-5);
    p.cell_reference_temperature_kelvin.assign(n,300);
    p.mechanical.recover_nodal_force_residual = true;
    for (std::size_t i=0;i<p.thermal.mesh.nodes.size();++i) {
        const auto x = p.thermal.mesh.nodes[i].x;
        if (x==0 || x==.02) p.thermal.dirichlet_constraints.push_back({i,310});
        p.mechanical.prescribed_displacements.push_back({i,{0,0,0},{x==0,true,true}});
    }
    return p;
}
template<class E,class F> void rejects(F f) {
    bool caught=false;try{f();}catch(const E&){caught=true;}
    TOXAL_REQUIRE(caught);
}
}
TOXAL_TEST(thermoelastic_uniform_constrained_transverse_expansion) {
    auto p=sample();
    const auto r=physics::solve_one_way_thermoelastic_3d(p);
    TOXAL_REQUIRE(p.mechanical.cell_temperature_change_kelvin.empty());
    for(auto x:r.cell_temperature_change_kelvin) TOXAL_REQUIRE_NEAR(x,10,1e-8);
    for(std::size_t i=0;i<p.thermal.mesh.nodes.size();++i)
        TOXAL_REQUIRE_NEAR(r.mechanical_solution.displacement[i][0],1e-4*5./3*p.thermal.mesh.nodes[i].x,1e-12);
    for(auto s:r.mechanical_solution.cell_stress) {
        TOXAL_REQUIRE_NEAR(s[0],0,.001);
        TOXAL_REQUIRE_NEAR(s[1],-2e9*1e-4/.75,.001);
        TOXAL_REQUIRE_NEAR(s[2],s[1],.001);
    }
    TOXAL_REQUIRE_NEAR(r.thermal_balance.signed_balance_defect,0,1e-9);
    TOXAL_REQUIRE_NEAR(r.mechanical_solution.strain_energy_joules,2e9*1e-8/.75*.02*.005*.005,1e-10);
}
TOXAL_TEST(thermoelastic_cell_reference_and_negative_alpha) {
    auto p=sample();
    auto& alpha=p.mechanical.cell_thermal_expansion_per_kelvin;
    for(std::size_t i=0;i<alpha.size();++i) {
        p.cell_reference_temperature_kelvin[i]=i%2?320:310;
        alpha[i]=-1e-5;
    }
    const auto r=physics::solve_one_way_thermoelastic_3d(p);
    auto m=p.mechanical;m.cell_temperature_change_kelvin=r.cell_temperature_change_kelvin;
    const auto direct=physics::solve_linear_elasticity_3d(m);
    TOXAL_REQUIRE(r.mechanical_solution.displacement==direct.displacement);
    for(std::size_t i=0;i<alpha.size();++i)
        TOXAL_REQUIRE_NEAR(r.cell_temperature_change_kelvin[i],i%2?-10:0,1e-8);
}
TOXAL_TEST(thermoelastic_rejects_invalid_transfer_before_solve) {
    auto p=sample();
    auto bad=p;bad.mechanical.mesh.nodes[0].x+=1e-6;
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
    bad=p;std::swap(bad.mechanical.mesh.elements[0],bad.mechanical.mesh.elements[1]);
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
    bad=p;bad.cell_reference_temperature_kelvin.pop_back();
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
    bad=p;bad.cell_reference_temperature_kelvin[0]=std::numeric_limits<double>::quiet_NaN();
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
    bad=p;bad.mechanical.cell_temperature_change_kelvin.assign(p.thermal.mesh.elements.size(),0);
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
    bad=p;bad.mechanical.cell_thermal_expansion_per_kelvin.pop_back();
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(bad);});
}
TOXAL_TEST(thermoelastic_rejects_gauge_and_nonconvergence) {
    auto p=sample();p.thermal.dirichlet_constraints.clear();
    rejects<std::invalid_argument>([&]{(void)physics::solve_one_way_thermoelastic_3d(p);});
    p=sample();linalg::SolverOptions low;low.max_iterations=1;low.relative_tolerance=1e-15;low.absolute_tolerance=0;
    p.thermal.cell_source.assign(p.thermal.mesh.elements.size(),2e5);
    rejects<std::runtime_error>([&]{(void)physics::solve_one_way_thermoelastic_3d(p,low);});
    p=sample();
    rejects<std::runtime_error>([&]{(void)physics::solve_one_way_thermoelastic_3d(p,{},low);});
}
