#include "test_framework.hpp"
#include "toxal/physics/optical_electrothermal_3d.hpp"
#include <algorithm>
#include <cmath>

using namespace toxal;
using namespace physics;
namespace {
constexpr double L=1e-6;
const linalg::SolverOptions solver{4000,1e-11,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
OpticalElectrothermal3DProblem fixture(unsigned n=2,double beta=0.) {
    auto b=fem::make_box_mesh_3d(0,L,0,L,0,L,n,n,n);
    OpticalElectrothermal3DProblem p;
    p.electrical.mesh=p.thermal.mesh=b.mesh;
    p.electrical.cell_diffusivity.assign(b.mesh.elements.size(),1000.);
    p.thermal.cell_diffusivity.assign(b.mesh.elements.size(),1.7);
    p.thermal.cell_source.assign(b.mesh.elements.size(),2e12);
    p.conductivity_relative_slope_per_K.assign(b.mesh.elements.size(),beta);
    for(std::size_t i=0;i<b.mesh.nodes.size();++i) {
        const double z=b.mesh.nodes[i].z;
        if(z==0.||z==L) {
            p.electrical.dirichlet_constraints.push_back({i,.2*z/L});
            p.thermal.dirichlet_constraints.push_back({i,300.});
        }
    }
    p.optical_heat_cells={{{0.,.23*L,.61*L,L},{0.,.19*L,.73*L,L},{0.,.17*L,.58*L,L}}};
    for(unsigned i=0;i<=64;++i)p.optical_planes_m.push_back(L*i/64.);
    p.optical_relative_permittivity.assign(64,{2.3,.15});
    p.illumination={650e-9,1.,1.35,2e8};
    return p;
}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(optical_electrothermal_exact_staged_superposition_and_weak_ledger) {
    auto p=fixture();
    const auto r=solve_optical_electrothermal_3d(p,{},solver,solver);
    TOXAL_REQUIRE(r.converged()&&r.history.size()==1);
    const auto base=fem::solve_scalar_diffusion_3d(p.thermal,solver);
    const auto optical=fem::solve_scalar_diffusion_3d_with_assembled_load(
        p.thermal,r.optical.tetrahedral.nodal_load_W,solver);
    const auto dc=solve_one_way_electrothermal_3d({p.electrical,p.thermal},solver,solver);
    for(std::size_t i=0;i<base.values.size();++i)
        TOXAL_REQUIRE_NEAR(r.thermal.values[i],optical.values[i]+dc.thermal_solution.values[i]-base.values[i],1e-7);
    const auto& a=r.ledger;
    TOXAL_REQUIRE_NEAR(a.joule_power_W,4e-5,1e-14);
    TOXAL_REQUIRE_NEAR(a.terminal_input_power_W,a.joule_power_W,1e-14);
    TOXAL_REQUIRE_NEAR(a.total_terminal_outward_current_A,0.,1e-13);
    TOXAL_REQUIRE_NEAR(a.base_generated_W,2e-6,1e-16);
    TOXAL_REQUIRE_NEAR(a.optical_deposited_W,a.optical_absorbed_W,1e-14);
    TOXAL_REQUIRE_NEAR(a.thermal_generated_W,a.base_generated_W+a.joule_power_W+a.optical_deposited_W,1e-14);
    TOXAL_REQUIRE_NEAR(a.thermal_balance.signed_balance_defect,0.,1e-14);
}
TOXAL_TEST(optical_electrothermal_feedback_signs_and_returned_material_closure) {
    const auto base=solve_optical_electrothermal_3d(fixture(),{},solver,solver);
    for(double beta:{-.002,.002,.01}) {
        auto p=fixture(2,beta);
        const auto r=solve_optical_electrothermal_3d(p,{},solver,solver);
        TOXAL_REQUIRE(r.converged()&&r.history.size()>1);
        TOXAL_REQUIRE(r.history.back().max_temperature_defect_K<=1e-6);
        TOXAL_REQUIRE(r.history.back().max_relative_conductivity_defect<=1e-8);
        if(beta>0)TOXAL_REQUIRE(r.ledger.joule_power_W>base.ledger.joule_power_W);
        else TOXAL_REQUIRE(r.ledger.joule_power_W<base.ledger.joule_power_W);
        TOXAL_REQUIRE_NEAR(r.ledger.optical_deposited_W,base.ledger.optical_deposited_W,0.);
        for(std::size_t i=0;i<p.electrical.mesh.elements.size();++i) {
            double mean=0.;for(auto j:p.electrical.mesh.elements[i])mean+=r.temperature_used_K[j]/4.;
            TOXAL_REQUIRE_NEAR(r.conductivity_used_S_m[i],1000*(1+beta*(mean-300.)),1e-10);
        }
    }
}
TOXAL_TEST(optical_electrothermal_iteration_limit_last_stage_and_input_guards) {
    auto p=fixture(2,.01);
    OpticalElectrothermal3DOptions o;o.max_iterations=1;
    const auto r=solve_optical_electrothermal_3d(p,o,solver,solver);
    TOXAL_REQUIRE(!r.converged()&&r.status==OpticalElectrothermal3DStatus::IterationLimit&&r.history.size()==1);
    TOXAL_REQUIRE_NEAR(r.ledger.thermal_balance.signed_balance_defect,0.,1e-14);
    TOXAL_REQUIRE(r.history.back().max_temperature_defect_K>o.temperature_tolerance_K);
    auto wrong=p;wrong.thermal.mesh.nodes[0].x+=1e-12;
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_electrothermal_3d(wrong,{},solver,solver);}));
    wrong=p;wrong.electrical.cell_source.assign(wrong.electrical.mesh.elements.size(),0.);
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_electrothermal_3d(wrong,{},solver,solver);}));
    wrong=p;wrong.conductivity_relative_slope_per_K.pop_back();
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_electrothermal_3d(wrong,{},solver,solver);}));
    wrong=p;wrong.thermal.dirichlet_constraints.clear();
    bool failed=false;try{(void)solve_optical_electrothermal_3d(wrong,{},solver,solver);}catch(const std::exception&){failed=true;}
    TOXAL_REQUIRE(failed);
    o={};o.maximum_conductivity_factor=1.08;
    const auto bounded=solve_optical_electrothermal_3d(p,o,solver,solver);
    TOXAL_REQUIRE(!bounded.converged()&&bounded.status==OpticalElectrothermal3DStatus::ConductivityBound);
    TOXAL_REQUIRE(bounded.history.size()==1);
    TOXAL_REQUIRE_NEAR(bounded.ledger.thermal_balance.signed_balance_defect,0.,1e-14);
    TOXAL_REQUIRE(std::isinf(bounded.history.back().max_relative_conductivity_defect));
    o={};o.maximum_conductivity_factor=1.001;
    TOXAL_REQUIRE(rejects([&]{(void)solve_optical_electrothermal_3d(p,o,solver,solver);}));
}
TOXAL_TEST(optical_electrothermal_dark_zero_dc_and_source) {
    auto p=fixture();p.illumination.irradiance_W_m2=0.;
    for(auto& c:p.electrical.dirichlet_constraints)c.value=0.;
    std::fill(p.thermal.cell_source.begin(),p.thermal.cell_source.end(),0.);
    const auto r=solve_optical_electrothermal_3d(p,{},solver,solver);
    TOXAL_REQUIRE(r.converged());
    TOXAL_REQUIRE_NEAR(r.ledger.optical_deposited_W,0.,0.);
    TOXAL_REQUIRE_NEAR(r.ledger.joule_power_W,0.,0.);
    TOXAL_REQUIRE_NEAR(r.ledger.expected_generated_W,0.,0.);
    for(double T:r.thermal.values)TOXAL_REQUIRE_NEAR(T,300.,1e-8);
}
