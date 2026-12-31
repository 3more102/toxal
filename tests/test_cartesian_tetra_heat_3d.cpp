#include "test_framework.hpp"
#include "toxal/physics/cartesian_tetra_heat_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <algorithm>
#include <numeric>
#include <stdexcept>
using namespace toxal;
using namespace toxal::physics;
TOXAL_TEST(cartesian_tetra_heat_exact_uniform_and_first_moments) {
    fvm::CartesianCellFaces3D faces{{{0.,.41,1.2,2.},{0.,.7,1.4,3.},{0.,.13,.51,1.}}};
    auto mesh=fem::make_box_mesh_3d(0,2,0,3,0,1,3,2,4).mesh;
    // Genuinely oblique interior tetra vertices while all exterior faces
    // remain on the exact source box.
    for(auto& p:mesh.nodes)if(p.x>0&&p.x<2&&p.y>0&&p.y<3&&p.z>0&&p.z<1){p.x+=.06;p.y-=.05;p.z+=.02;}
    const std::vector<double> uniform(27,2.);
    auto u=project_cartesian_tetra_heat_3d(faces,uniform,mesh);
    TOXAL_REQUIRE_NEAR(u.source_power_W,12.,1e-12);
    std::vector<double> expected(mesh.nodes.size(),0);
    for(std::size_t e=0;e<mesh.elements.size();++e){
        auto volume=std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(mesh,e).signed_jacobian_determinant)/6;
        TOXAL_REQUIRE_NEAR(u.cell_density_W_m3[e],2.,1e-12);
        for(auto n:mesh.elements[e])expected[n]+=2*volume/4;
    }
    for(std::size_t n=0;n<expected.size();++n)TOXAL_REQUIRE_NEAR(u.nodal_load_W[n],expected[n],1e-12);
    std::vector<double> q(27);
    for(std::size_t i=0;i<q.size();++i)q[i]=static_cast<double>(i+1);
    auto r=project_cartesian_tetra_heat_3d(faces,q,mesh);
    double power=0,x=0,y=0,z=0;
    for(std::size_t k=0;k<3;++k)for(std::size_t j=0;j<3;++j)for(std::size_t i=0;i<3;++i){
        const auto id=i+3*(j+3*k);
        const auto v=(faces[0][i+1]-faces[0][i])*(faces[1][j+1]-faces[1][j])*(faces[2][k+1]-faces[2][k]);
        TOXAL_REQUIRE_NEAR(r.source_cell_covered_volume_m3[id],v,1e-12);
        const double w=v*q[id];power+=w;
        x+=w*(faces[0][i]+faces[0][i+1])/2;
        y+=w*(faces[1][j]+faces[1][j+1])/2;
        z+=w*(faces[2][k]+faces[2][k+1])/2;
    }
    double px=0,py=0,pz=0;
    for(std::size_t n=0;n<mesh.nodes.size();++n){
        px+=r.nodal_load_W[n]*mesh.nodes[n].x;py+=r.nodal_load_W[n]*mesh.nodes[n].y;pz+=r.nodal_load_W[n]*mesh.nodes[n].z;
    }
    TOXAL_REQUIRE_NEAR(r.deposited_power_W,power,1e-11);
    TOXAL_REQUIRE_NEAR(px,x,1e-11);TOXAL_REQUIRE_NEAR(py,y,1e-11);TOXAL_REQUIRE_NEAR(pz,z,1e-11);
    TOXAL_REQUIRE(r.positive_intersections>mesh.elements.size());
}
TOXAL_TEST(cartesian_tetra_heat_dark_bounds_and_geometry_guards) {
    const fvm::CartesianCellFaces3D faces{{{0.,.5,1.},{0.,.5,1.},{0.,.5,1.}}};
    auto mesh=fem::make_box_mesh_3d(0,1,0,1,0,1,2,2,2).mesh;
    auto dark=project_cartesian_tetra_heat_3d(faces,std::vector<double>(8,0),mesh);
    TOXAL_REQUIRE(dark.deposited_power_W==0&&std::all_of(dark.nodal_load_W.begin(),dark.nodal_load_W.end(),[](double q){return q==0;}));
    const auto reject=[](auto fn){try{fn();}catch(const std::invalid_argument&){return true;}return false;};
    TOXAL_REQUIRE(reject([&]{(void)project_cartesian_tetra_heat_3d(faces,std::vector<double>(7,1),mesh);}));
    TOXAL_REQUIRE(reject([&]{(void)project_cartesian_tetra_heat_3d(faces,std::vector<double>(8,-1),mesh);}));
    auto bad=faces;bad[1][1]=bad[1][0];
    TOXAL_REQUIRE(reject([&]{(void)project_cartesian_tetra_heat_3d(bad,std::vector<double>(8,1),mesh);}));
    auto missing=mesh;missing.elements.pop_back();
    TOXAL_REQUIRE(reject([&]{(void)project_cartesian_tetra_heat_3d(faces,std::vector<double>(8,1),missing);}));
    bad=faces;bad[0].back()=1.1;
    TOXAL_REQUIRE(reject([&]{(void)project_cartesian_tetra_heat_3d(bad,std::vector<double>(8,1),mesh);}));
}
TOXAL_TEST(cartesian_optical_tetra_pipeline_live_thermal_power_audit) {
    constexpr double L=1e-6;
    const fvm::CartesianCellFaces3D faces{{{0.,.37*L,L},{0.,.63*L,L},{0.,.18*L,.49*L,.83*L,L}}};
    const auto box=fem::make_box_mesh_3d(0,L,0,L,0,L,2,2,5);
    std::vector<double> planes(33);for(std::size_t j=0;j<planes.size();++j)planes[j]=L*static_cast<double>(j)/32;
    const std::vector<optics::Complex> eps(32,{2.25,.2});
    const PlanarIllumination light{650e-9,1.,1.5,1e8};
    auto result=project_cartesian_optical_tetra_heat_3d(faces,planes,eps,light,box.mesh);
    TOXAL_REQUIRE(result.cartesian.absorbed_W>0);
    TOXAL_REQUIRE_NEAR(result.tetrahedral.deposited_power_W,result.cartesian.absorbed_W,1e-15);
    fem::ScalarDiffusion3DProblem p;p.mesh=box.mesh;p.diffusivity=[](double,double,double){return 1.7;};
    for(std::size_t i=0;i<box.mesh.nodes.size();++i)if(box.mesh.nodes[i].z==0||box.mesh.nodes[i].z==L)p.dirichlet_constraints.push_back({i,300});
    const linalg::SolverOptions opts{4000,2e-11,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
    auto t=fem::solve_scalar_diffusion_3d_with_assembled_load(p,result.tetrahedral.nodal_load_W,opts);
    TOXAL_REQUIRE(t.linear_solver.converged);
    auto audit=fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(p,t.values,result.tetrahedral.nodal_load_W);
    TOXAL_REQUIRE_NEAR(audit.generated_heat,result.cartesian.absorbed_W,1e-15);
    TOXAL_REQUIRE_NEAR(audit.constraint_outward_heat,audit.generated_heat,1e-12);
}
