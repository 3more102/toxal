#include "test_framework.hpp"
#include "toxal/physics/planar_photothermal_3d.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
using namespace toxal;
using namespace toxal::physics;

TOXAL_TEST(planar_transfer_cache_exact_and_reciprocal) {
    auto mesh=fem::make_box_mesh_3d(0,2,0,3,0,1,2,2,7).mesh;
    const std::array z{0.,.013,.19,.502,.78,.99,1.};
    PlanarP1Transfer3D cache(mesh,z,6);
    TOXAL_REQUIRE(cache.stored_intersections()>mesh.elements.size());
    std::vector<double> field;
    for(const auto& p:mesh.nodes)field.push_back(4+2*p.x-3*p.y+7*p.z);
    const auto av=cache.average(field);
    TOXAL_REQUIRE(av==average_planar_p1_field_3d(mesh,z,field,6));
    for(std::size_t j=0;j<av.size();++j)
        TOXAL_REQUIRE_NEAR(av[j],1.5+7*(z[j]+z[j+1])/2,1e-13);
    for(double flux:{0.,.125,8.,1000.}) {
        const std::array loss{.03,.04,.08,.12,.17,.18};
        const auto load=cache.project(loss,flux,true);
        const auto raw=project_planar_absorption_p1_heat_3d(mesh,z,loss,flux,6);
        TOXAL_REQUIRE(load.nodal_load_W==raw.nodal_load_W);
        TOXAL_REQUIRE(load.cell_density_W_m3==raw.cell_density_W_m3);
        TOXAL_REQUIRE(cache.project(loss,flux,false).cell_density_W_m3==
            project_nonmatching_planar_absorption_heat_3d(mesh,z,loss,flux,6).cell_density_W_m3);
        const auto left=std::inner_product(field.begin(),field.end(),load.nodal_load_W.begin(),0.);
        const auto right=std::inner_product(av.begin(),av.end(),load.slab_power_W.begin(),0.);
        TOXAL_REQUIRE_NEAR(left,right,1e-10*std::max(1.,std::abs(right)));
    }
    mesh.nodes.clear(); // owning geometry snapshot
    TOXAL_REQUIRE(cache.average(field)==av);
}
TOXAL_TEST(planar_transfer_cache_rejects_invalid_geometry_and_inputs) {
    const auto mesh=fem::make_box_mesh_3d(0,2,0,3,0,1,1,1,3).mesh;
    const std::array z{0.,.3,1.};
    const auto rejects=[](auto f){try{f();}catch(const std::invalid_argument&){return true;}return false;};
    TOXAL_REQUIRE(rejects([&]{PlanarP1Transfer3D cache(mesh,z,5);}));
    TOXAL_REQUIRE(rejects([&]{PlanarP1Transfer3D cache(mesh,std::array{0.,.3,.3,1.},6);}));
    PlanarP1Transfer3D cache(mesh,z,6);
    TOXAL_REQUIRE(rejects([&]{(void)cache.project(std::array{.6,.7},1.,true);}));
    TOXAL_REQUIRE(rejects([&]{(void)cache.project(std::array{.2,-.1},1.,false);}));
    TOXAL_REQUIRE(rejects([&]{(void)cache.project(std::array{.2,.1},-1.,true);}));
    TOXAL_REQUIRE(rejects([&]{(void)cache.average(std::vector<double>(mesh.nodes.size()-1));}));
    TOXAL_REQUIRE(rejects([&]{(void)cache.average(std::vector<double>(mesh.nodes.size(),std::numeric_limits<double>::infinity()));}));
}
TOXAL_TEST(planar_transfer_cache_actual_feedback_matches_legacy) {
    constexpr double L=0x1p-20;
    const auto box=fem::make_box_mesh_3d(0,L,0,L,0,L,2,2,9);
    PlanarPhotothermal3DProblem p;
    p.thermal.mesh=box.mesh;
    p.thermal.diffusivity=[](double,double,double){return 1.7;};
    for(std::size_t i=0;i<box.mesh.nodes.size();++i)
        if(box.mesh.nodes[i].z==0||box.mesh.nodes[i].z==L)
            p.thermal.dirichlet_constraints.push_back({i,300});
    for(int j=0;j<=32;++j)p.optical_planes_m.push_back(L*j/32);
    p.relative_permittivity.assign(32,{2.4,.2});
    p.vacuum_wavelength_m=1.5*L;p.aperture_m2=L*L;p.irradiance_W_m2=2e8;
    const std::vector<optics::Complex> slope(32,{.0002,.0001});
    for(auto mode:{PlanarHeatProjection::CellAverage,PlanarHeatProjection::ConsistentP1}) {
        p.projection=mode;
        PlanarThermoOptic3DOptions o;
        const linalg::SolverOptions opts{4000,2e-11,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
        const auto a=solve_planar_thermo_optic_3d(p,slope,o,opts);
        o.reuse_transfer_geometry=true;
        const auto b=solve_planar_thermo_optic_3d(p,slope,o,opts);
        TOXAL_REQUIRE(a.converged&&b.converged);
        TOXAL_REQUIRE(a.iterations==b.iterations);
        TOXAL_REQUIRE(a.fields.thermal.values==b.fields.thermal.values);
        TOXAL_REQUIRE(a.slab_temperature_solved_K==b.slab_temperature_solved_K);
        TOXAL_REQUIRE(a.permittivity_used==b.permittivity_used);
        TOXAL_REQUIRE(a.fields.deposited_heat.cell_density_W_m3==b.fields.deposited_heat.cell_density_W_m3);
        TOXAL_REQUIRE(a.fields.deposited_heat.nodal_load_W==b.fields.deposited_heat.nodal_load_W);
        o.max_iterations=1;
        const auto capped=solve_planar_thermo_optic_3d(p,slope,o,opts);
        TOXAL_REQUIRE(!capped.converged && capped.iterations==1);
    }
}
