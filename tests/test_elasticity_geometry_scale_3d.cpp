#include "test_framework.hpp"
#include "toxal/physics/linear_elasticity_3d.hpp"
#include <cmath>
using namespace toxal::physics;
using namespace toxal::fem;
namespace {
LinearElasticity3DProblem scaled_traction_wall(double s, bool partial) {
    auto box = make_box_mesh_3d(0,s,0,s/2,0,s/4,2,2,2);
    LinearElasticity3DProblem p;
    p.mesh=box.mesh;
    p.cell_materials.assign(p.mesh.elements.size(),{2000/s,0.27});
    p.recover_nodal_force_residual=true;
    for(std::size_t i=0;i<p.mesh.nodes.size();++i){
        const auto x=p.mesh.nodes[i];
        if(x.x!=0)continue;
        std::array<bool,3> active{true,!partial,!partial};
        if(partial&&x.y==0&&x.z==0)active={true,true,true};
        else if(partial&&x.y==s/2&&x.z==0)active={true,false,true};
        p.prescribed_displacements.push_back({i,{0,-0.0027*x.y,-0.0027*x.z},active});
    }
    for(const auto&f:box.boundary_faces){
        if(p.mesh.nodes[f[0]].x==s&&p.mesh.nodes[f[1]].x==s&&p.mesh.nodes[f[2]].x==s)
            p.face_tractions.push_back({f,{20/s,0,0}});
    }
    return p;
}
void verify_scaled_wall(bool partial){
    for(int exp:{-280,0,280}){
        const double s=std::ldexp(1.,exp);
        auto p=scaled_traction_wall(s,partial);
        toxal::linalg::SolverOptions o;
        o.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
        o.relative_tolerance=1e-12;o.absolute_tolerance=0;
        const auto r=solve_linear_elasticity_3d(p,o);
        TOXAL_REQUIRE(r.linear_solver.converged);
        double reaction=0;
        for(std::size_t i=0;i<p.mesh.nodes.size();++i){
            const auto x=p.mesh.nodes[i];
            TOXAL_REQUIRE_NEAR(r.displacement[i][0]/s,0.01*x.x/s,1e-11);
            TOXAL_REQUIRE_NEAR(r.displacement[i][1]/s,-0.0027*x.y/s,1e-11);
            TOXAL_REQUIRE_NEAR(r.displacement[i][2]/s,-0.0027*x.z/s,1e-11);
            reaction+=r.nodal_force_residual_N[i][0]/s;
        }
        for(const auto&stress:r.cell_stress){
            TOXAL_REQUIRE_NEAR(stress[0]*s,20,1e-7);
            for(std::size_t j=1;j<6;++j)TOXAL_REQUIRE_NEAR(stress[j]*s,0,1e-7);
        }
        TOXAL_REQUIRE_NEAR(reaction,-2.5,1e-8);
        TOXAL_REQUIRE_NEAR(r.strain_energy_joules/s/s,0.0125,1e-10);
    }
}
}
TOXAL_TEST(elasticity_3d_full_anchor_angles_are_scale_invariant){verify_scaled_wall(false);}
TOXAL_TEST(elasticity_3d_partial_anchor_traction_area_is_scale_invariant){verify_scaled_wall(true);}
TOXAL_TEST(elasticity_3d_collinear_full_constraints_remain_invalid_at_extreme_scales){
    for(int exp:{-280,0,280}){
        const double s=std::ldexp(1.,exp);
        auto p=scaled_traction_wall(s,false);
        p.prescribed_displacements.clear();
        for(std::size_t i=0;i<p.mesh.nodes.size();++i){
            const auto x=p.mesh.nodes[i];
            if(x.x==0&&x.y==0)p.prescribed_displacements.push_back({i,{0,0,0}});
        }
        bool rejected=false;
        try{(void)solve_linear_elasticity_3d(p);}catch(const std::invalid_argument&){rejected=true;}
        TOXAL_REQUIRE(rejected);
    }
}
