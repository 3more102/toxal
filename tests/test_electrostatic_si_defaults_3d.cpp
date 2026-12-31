#include "test_framework.hpp"
#include "toxal/physics/electrostatics_3d.hpp"
#include "toxal/physics/electrode_charge_3d.hpp"
#include "toxal/physics/floating_conductor_schur_3d.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

using namespace toxal;
namespace {
constexpr double eps=4*8.8541878128e-12;
struct Plate {
    physics::Electrostatics3DProblem p;
    std::vector<physics::ElectrodeBoundaryGroup3D> groups;
    double length;
};
Plate plate(double L,double voltage,std::size_t n){
    auto box=fem::make_box_mesh_3d(0.,L,0.,L,0.,L,n,2,2);
    Plate a{{},{{10,{}},{20,{}}},L};
    a.p.mesh=box.mesh;
    a.p.permittivity=[](double,double,double){return eps;};
    for(auto f:box.boundary_faces){
        if(std::all_of(f.begin(),f.end(),[&](std::size_t i){return a.p.mesh.nodes[i].x==0.;})){
            a.groups[0].faces.push_back(f);
            a.p.potential_faces.push_back({f,[](double,double,double){return 0.;}});
        }
        if(std::all_of(f.begin(),f.end(),[&](std::size_t i){return a.p.mesh.nodes[i].x==L;})){
            a.groups[1].faces.push_back(f);
            a.p.potential_faces.push_back({f,[voltage](double,double,double){return voltage;}});
        }
    }
    return a;
}
void check_field(const Plate&a,const physics::Electrostatics3DResult&r,double voltage){
    TOXAL_REQUIRE(r.linear_solver.converged);
    for(std::size_t i=0;i<r.potential.size();i++)
        TOXAL_REQUIRE_NEAR(r.potential[i],voltage*a.p.mesh.nodes[i].x/a.length,1e-8*std::max(1.,std::abs(voltage)));
    for(auto E:r.electric_field){
        TOXAL_REQUIRE_NEAR(E.x*a.length,-voltage,1e-7);
        TOXAL_REQUIRE_NEAR(E.y*a.length,0.,1e-7);
        TOXAL_REQUIRE_NEAR(E.z*a.length,0.,1e-7);
    }
    if(voltage)TOXAL_REQUIRE_NEAR(r.stored_energy_joules/(.5*eps*a.length*voltage*voltage),1.,1e-8);
    else TOXAL_REQUIRE(r.stored_energy_joules==0.);
}
}

TOXAL_TEST(electrostatic_default_preserves_si_scale_across_dielectric_plates){
    for(double L:{1e-6,1e-3,1.}) for(double voltage:{-.2,2.}){
        auto a=plate(L,voltage,4);
        auto r=physics::solve_electrostatics_3d(a.p);
        TOXAL_REQUIRE(r.linear_solver.iterations>0);
        check_field(a,r,voltage);
    }
}
TOXAL_TEST(electrostatic_default_homogeneous_ground_has_zero_residual){
    auto a=plate(1e-6,0.,4);
    auto r=physics::solve_electrostatics_3d(a.p);
    check_field(a,r,0.);
    TOXAL_REQUIRE(r.linear_solver.iterations==0);
}
TOXAL_TEST(electrostatic_default_tiny_tetrahedron_prescribed_volume_charge){
    double L=1e-6;
    physics::Electrostatics3DProblem p;
    p.mesh={{{0,0,0},{L,0,0},{0,L,0},{0,0,L}},{{0,1,2,3}}};
    p.cell_permittivity={eps};
    // K11=eps L/6; load=rho L^3/24. Exact discrete free voltage=2 V.
    p.cell_free_charge_density={8*eps/(L*L)};
    p.potential_constraints={{0,0.},{2,0.},{3,0.}};
    auto r=physics::solve_electrostatics_3d(p);
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE_NEAR(r.potential[1],2.,1e-10);
}
TOXAL_TEST(electrostatic_default_both_capacitance_operators_micro_dielectric){
    auto a=plate(1e-6,2.,4);
    auto raw=physics::extract_capacitance_matrix_3d(a.p,a.groups);
    auto discrete=physics::extract_discrete_capacitance_matrix_3d(a.p,a.groups);
    for(const auto& matrix:{raw.matrix_farads,discrete.matrix_farads}){
        TOXAL_REQUIRE(matrix.size()==4);
        for(std::size_t i=0;i<4;i++)
            TOXAL_REQUIRE_NEAR(matrix[i]/(eps*a.length),(i==0||i==3)?1.:-1.,1e-7);
    }
}
TOXAL_TEST(electrostatic_default_floating_schur_micro_dielectric){
    auto a=plate(1e-6,0.,4);
    auto r=physics::solve_floating_conductor_schur_3d(
        a.p,a.groups,std::vector<physics::FixedElectrodePotential3D>{{10,0.}},
        std::vector<physics::FloatingElectrodeCharge3D>{{20,2*eps*a.length}});
    TOXAL_REQUIRE_NEAR(r.terminals.potential_volts[1],2.,1e-7);
    check_field(a,r.field,2.);
}
TOXAL_TEST(electrostatic_default_explicit_options_are_not_rewritten){
    auto a=plate(1e-6,2.,4);
    linalg::SolverOptions loose;
    loose.absolute_tolerance=1.;
    auto r=physics::solve_electrostatics_3d(a.p,loose);
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE(r.linear_solver.iterations==0);
    linalg::SolverOptions strict;
    strict.absolute_tolerance=0.;
    strict.preconditioner=linalg::PreconditionerType::None;
    check_field(a,physics::solve_electrostatics_3d(a.p,strict),2.);
}
