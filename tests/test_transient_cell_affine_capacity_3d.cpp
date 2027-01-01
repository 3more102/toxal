#include "test_framework.hpp"
#include "toxal/fem/transient_heat_3d.hpp"
#include "toxal/fem/adaptive_heat_3d.hpp"
#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "../src/fem/transient_heat_3d_internal.hpp"
#include <limits>
using namespace toxal::fem;
namespace {
TransientHeat3DProblem pair_mesh(){
    TransientHeat3DProblem p;
    p.diffusion.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1}},{{0,1,2,3},{0,2,1,4}}};
    p.diffusion.cell_diffusivity={1,1};
    p.cell_affine_volumetric_capacity={{1,2,3,4},{5,6,7,8}};
    p.initial_temperature.assign(5,2.);
    return p;
}
template<class F> bool reject(F f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(transient_cell_affine_capacity_exact_shared_vertex_mass){
    const auto p=pair_mesh();
    const auto m=detail::prepare_transient_heat_3d(p,0).mass;
    TOXAL_REQUIRE_NEAR(m->at(0,0),96./720,2e-17);
    TOXAL_REQUIRE_NEAR(m->at(0,1),51./720,2e-17);
    TOXAL_REQUIRE_NEAR(m->at(3,3),36./720,2e-17);
    TOXAL_REQUIRE(m->at(3,4)==0.);
    TOXAL_REQUIRE(m->at(0,1)==m->at(1,0));
}
TOXAL_TEST(transient_cell_affine_capacity_equivalent_nodal_layout){
    auto p=pair_mesh();
    p.cell_affine_volumetric_capacity[1]={1,3,2,8};
    const auto a=detail::prepare_transient_heat_3d(p,0).mass;
    p.cell_affine_volumetric_capacity.clear();
    p.nodal_volumetric_capacity={1,2,3,4,8};
    const auto b=detail::prepare_transient_heat_3d(p,0).mass;
    TOXAL_REQUIRE(a->exactly_equal(*b));
}
TOXAL_TEST(transient_cell_affine_capacity_manufactured_uniform_heating){
    for(bool dynamic_k:{false,true}){
        auto p=pair_mesh();
        p.cell_positive_affine_source=p.cell_affine_volumetric_capacity;
        if(dynamic_k){p.diffusion.cell_diffusivity.clear();p.time_dependent_diffusivity=[](double,double,double,double t){return 1+t;};}
        for(auto scheme:{TransientHeat3DScheme::BackwardEuler,TransientHeat3DScheme::CrankNicolson}){
            TransientHeat3DOptions o;o.scheme=scheme;o.time_step=.125;o.steps=4;
            const auto r=solve_transient_heat_3d(p,o);
            for(double x:r.temperature)TOXAL_REQUIRE_NEAR(x,2.5,2e-10);
            TOXAL_REQUIRE_NEAR(r.diagnostics.back().heat_content,3.75,5e-10);
            for(const auto& d:r.diagnostics)TOXAL_REQUIRE_NEAR(d.balance_residual,0.,1e-10);
        }
    }
}
TOXAL_TEST(transient_cell_affine_capacity_adaptive_temporal_integration){
    auto p=pair_mesh();p.cell_positive_affine_source=p.cell_affine_volumetric_capacity;
    AdaptiveHeat3DOptions o;o.end_time=.5;o.initial_step=.125;o.max_step=.25;
    const auto r=solve_adaptive_heat_3d(p,o);
    TOXAL_REQUIRE(r.final_time==.5);
    for(double x:r.temperature)TOXAL_REQUIRE_NEAR(x,2.5,2e-10);
    TOXAL_REQUIRE_NEAR(r.diagnostics.back().heat_content,3.75,5e-10);
}
TOXAL_TEST(transient_cell_affine_capacity_rejects_incompatible_or_invalid_data){
    auto p=pair_mesh();
    auto invalid=p;invalid.cell_affine_volumetric_capacity.pop_back();
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.cell_affine_volumetric_capacity[0][0]=0.;
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.cell_affine_volumetric_capacity[0][0]=std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.nodal_volumetric_capacity.assign(5,1.);
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.cell_volumetric_capacity={1,2};
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.volumetric_capacity=[](double,double,double){return 1.;};
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.time_dependent_volumetric_capacity=[](double,double,double,double){return 1.;};
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.capacity_quadrature=TransientHeatCapacityQuadrature3D::DegreeThree;
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
    invalid=p;invalid.cell_affine_volumetric_capacity[0].fill(std::numeric_limits<double>::denorm_min());
    TOXAL_REQUIRE(reject([&]{(void)detail::prepare_transient_heat_3d(invalid,0);}));
}
TOXAL_TEST(transient_cell_affine_capacity_nonlinear_conflict_rejected){
    auto p=pair_mesh();p.diffusion.cell_diffusivity.clear();
    NonlinearHeatMaterial3D m;
    m.conductivity=[](double){return SymmetricTensor3D{1,1,1,0,0,0};};
    m.enthalpy_secant=[](double,double){return 1.;};
    bool rejected=false;
    try{(void)solve_nonlinear_heat_step_3d(p,m);}
    catch(const std::invalid_argument& e){
        rejected=std::string(e.what())=="Give the nonlinear thermal step exactly one constitutive material.";
    }
    TOXAL_REQUIRE(rejected);
}
