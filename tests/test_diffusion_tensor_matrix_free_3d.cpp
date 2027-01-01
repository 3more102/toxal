#include "test_framework.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include <array>
#include <limits>
using namespace toxal::fem;
using namespace toxal::linalg;
namespace {
TetrahedralMesh3D unit(){
 return {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(matrix_free_tensor_diffusion_mixed_contrast_matches_assembled){
 auto box=make_box_mesh_3d(0,1,0,1,0,1,3,3,3);
 ScalarDiffusion3DProblem p;p.mesh=box.mesh;
 for(std::size_t i=0;i<p.mesh.elements.size();++i){
  const double s=i%2?1.:100.;
  p.cell_diffusivity_tensors.push_back({10*s,3*s,2*s,2*s,.2*s,.3*s});
 }
 for(std::size_t i=0;i<p.mesh.nodes.size();++i){
  auto x=p.mesh.nodes[i];if(x.x==0||x.x==1)p.dirichlet_constraints.push_back({i,3+x.x});
 }
 p.cell_source.assign(p.mesh.elements.size(),.1);
 SolverOptions o{4000,1e-11,1e-12,PreconditionerType::Jacobi};
 auto mf=solve_scalar_diffusion_matrix_free_3d(p,o);auto ref=solve_scalar_diffusion_3d(p,o);
 TOXAL_REQUIRE(mf.forward.linear_solver.converged&&ref.linear_solver.converged);
 TOXAL_REQUIRE(mf.stored_volume_factors==p.mesh.elements.size());
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)TOXAL_REQUIRE_NEAR(mf.forward.values[i],ref.values[i],1e-8);
}
TOXAL_TEST(matrix_free_tensor_volume_exact_constant_and_mixed_range){
 auto mesh=unit();const std::array<SymmetricTensor3D,1> k{{{1e300,1,1e-300,0,0,0}}};
 std::array<double,4> u{1,1,2,3};
 auto a=apply_matrix_free_tensor_volume_3d(mesh,k,u);
 TOXAL_REQUIRE_NEAR(a[0],-1./6,1e-15);TOXAL_REQUIRE(a[1]==0);
 TOXAL_REQUIRE_NEAR(a[2],1./6,1e-15);TOXAL_REQUIRE_NEAR(a[3]/1e-300,1./3,1e-15);
 u.fill(1e308);a=apply_matrix_free_tensor_volume_3d(mesh,k,u);
 for(double x:a)TOXAL_REQUIRE(x==0);
}
TOXAL_TEST(matrix_free_tensor_volume_finite_opposite_extreme_inputs){
 auto mesh=unit();const std::array<SymmetricTensor3D,1> k{{{1e-308,1,1,0,0,0}}};
 const std::array<double,4> u{-1e308,1e308,-1e308,-1e308};
 auto a=apply_matrix_free_tensor_volume_3d(mesh,k,u);
 TOXAL_REQUIRE_NEAR(a[0],-1./3,1e-15);TOXAL_REQUIRE_NEAR(a[1],1./3,1e-15);
 TOXAL_REQUIRE(a[2]==0&&a[3]==0);
}
TOXAL_TEST(matrix_free_tensor_volume_rejects_invalid_and_output_overflow){
 auto mesh=unit();std::array<SymmetricTensor3D,1> k{{{1,1,1,2,0,0}}};
 const std::array<double,4> u{0,1,2,3};
 TOXAL_REQUIRE(rejects([&]{(void)apply_matrix_free_tensor_volume_3d(mesh,k,u);}));
 k[0]={1e308,1,1,0,0,0};const std::array<double,4> huge{0,1e308,0,0};
 bool threw=false;try{(void)apply_matrix_free_tensor_volume_3d(mesh,k,huge);}catch(const std::overflow_error&){threw=true;}
 TOXAL_REQUIRE(threw);
}
TOXAL_TEST(matrix_free_tensor_nonconvergence_and_gauge){
 ScalarDiffusion3DProblem p;p.mesh=make_box_mesh_3d(0,1,0,1,0,1,2,2,2).mesh;
 p.cell_diffusivity_tensors.assign(p.mesh.elements.size(),{2,3,4,.2,.1,.3});
 std::vector<double> b(p.mesh.nodes.size());b.front()=1;b.back()=-1;
 SolverOptions o{3000,1e-11,1e-12,PreconditionerType::Jacobi};
 auto a=solve_scalar_diffusion_matrix_free_3d(p,o,b);
 TOXAL_REQUIRE(a.forward.linear_solver.converged);
 auto ref=solve_scalar_diffusion_3d_with_assembled_load(p,b,o);
 for(std::size_t i=0;i<b.size();++i)TOXAL_REQUIRE_NEAR(a.forward.values[i],ref.values[i],1e-9);
 o.max_iterations=1;
 a=solve_scalar_diffusion_matrix_free_3d(p,o,b);
 TOXAL_REQUIRE(!a.forward.linear_solver.converged);
}
TOXAL_TEST(matrix_free_tensor_volume_does_not_invent_zero_cross_coupling){
 auto mesh=unit();
 const std::array<SymmetricTensor3D,1> k{{{1e300,1e-300,1,.25,1e149,0}}};
 const std::array<double,4> u{0,0,1,1};
 const auto a=apply_matrix_free_tensor_volume_3d(mesh,k,u);
 TOXAL_REQUIRE_NEAR(a[2]/1e-300,1./6,1e-15);
 TOXAL_REQUIRE_NEAR(a[3],1./6,1e-15);
 TOXAL_REQUIRE_NEAR(a[1]/1e149,1./6,1e-15);
}
