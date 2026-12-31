#include "test_framework.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <limits>
using namespace toxal::fem;
using namespace toxal::linalg;
namespace {
ScalarDiffusion3DProblem coupon(){
 auto box=make_box_mesh_3d(0,1,0,.5,0,.5,4,2,2);ScalarDiffusion3DProblem p;
 p.mesh=box.mesh;p.cell_diffusivity.assign(p.mesh.elements.size(),2.);
 for(std::size_t i=0;i<p.mesh.nodes.size();++i){
  auto x=p.mesh.nodes[i].x;if(x==0||x==1)p.dirichlet_constraints.push_back({i,300+10*x});
 }
 p.require_anchored_components=true;return p;
}
template<class F>void rejects(F f){bool b=false;try{f();}catch(const std::invalid_argument&){b=true;}TOXAL_REQUIRE(b);}
SolverOptions opts(){return {2000,1e-11,1e-12,PreconditionerType::Jacobi};}
}
TOXAL_TEST(matrix_free_diffusion_affine_and_heterogeneous_loads){
 auto p=coupon();
 auto a=solve_scalar_diffusion_matrix_free_3d(p,opts());
 TOXAL_REQUIRE(a.forward.linear_solver.converged&&a.operator_applications>1);
 TOXAL_REQUIRE(a.stored_volume_factors==p.mesh.elements.size());
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)
   TOXAL_REQUIRE_NEAR(a.forward.values[i],300+10*p.mesh.nodes[i].x,1e-8);
 for(std::size_t e=0;e<p.mesh.elements.size();++e)p.cell_diffusivity[e]=1+double(e%4);
 p.cell_source.assign(p.mesh.elements.size(),20.);
 std::vector<double> source(p.mesh.nodes.size(),.001);
 auto r=solve_scalar_diffusion_matrix_free_3d(p,opts(),source);
 auto ref=solve_scalar_diffusion_3d_with_assembled_load(p,source,opts());
 TOXAL_REQUIRE(r.forward.linear_solver.converged&&ref.linear_solver.converged);
 for(std::size_t i=0;i<source.size();++i)TOXAL_REQUIRE_NEAR(r.forward.values[i],ref.values[i],1e-8);
 auto b=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,r.forward.values,source);
 TOXAL_REQUIRE_NEAR(b.signed_balance_defect,0,1e-8);
}
TOXAL_TEST(matrix_free_diffusion_robin_neumann_and_face_dirichlet){
 auto box=make_box_mesh_3d(0,1,0,.5,0,.5,4,2,2);ScalarDiffusion3DProblem p;
 p.mesh=box.mesh;p.cell_diffusivity.assign(p.mesh.elements.size(),2.);
 for(auto f:box.boundary_faces){
  bool left=true,right=true,bottom=true;for(auto i:f){auto x=p.mesh.nodes[i];left&=x.x==0;right&=x.x==1;bottom&=x.z==0;}
  if(left)p.dirichlet_faces.push_back({f,[](double,double,double){return 300.;}});
  else if(right)p.robin_faces.push_back({f,[](double,double,double){return 4.;},[](double,double,double){return 320.;}});
  else if(bottom)p.neumann_faces.push_back({f,[](double,double,double){return 1.;}});
 }
 auto r=solve_scalar_diffusion_matrix_free_3d(p,opts());
 auto ref=solve_scalar_diffusion_3d(p,opts());
 TOXAL_REQUIRE(r.forward.linear_solver.converged&&ref.linear_solver.converged);
 TOXAL_REQUIRE(r.stored_robin_factors==3*p.robin_faces.size());
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)TOXAL_REQUIRE_NEAR(r.forward.values[i],ref.values[i],1e-8);
}
TOXAL_TEST(matrix_free_diffusion_gauge_fixed_and_incompatible){
 auto p=coupon();p.require_anchored_components=false;p.dirichlet_constraints.clear();
 std::vector<double>s(p.mesh.nodes.size());s[0]=1;s.back()=-1;
 auto a=solve_scalar_diffusion_matrix_free_3d(p,opts(),s);
 auto b=solve_scalar_diffusion_3d_with_assembled_load(p,s,opts());
 TOXAL_REQUIRE(a.forward.linear_solver.converged&&b.linear_solver.converged);
 for(std::size_t i=0;i<s.size();++i)TOXAL_REQUIRE_NEAR(a.forward.values[i],b.values[i],1e-9);
 s.back()=0;rejects([&]{(void)solve_scalar_diffusion_matrix_free_3d(p,opts(),s);});
 p=coupon();p.dirichlet_constraints.clear();for(std::size_t i=0;i<p.mesh.nodes.size();++i)p.dirichlet_constraints.push_back({i,double(i)});
 auto r=solve_scalar_diffusion_matrix_free_3d(p,opts());
 TOXAL_REQUIRE(r.forward.linear_solver.converged&&r.forward.linear_solver.iterations==0);
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)TOXAL_REQUIRE(r.forward.values[i]==double(i));
}
TOXAL_TEST(matrix_free_diffusion_validates_scope_and_iteration_limit){
 auto p=coupon();auto q=p;q.cell_diffusivity.clear();q.diffusivity=[](double,double,double){return 1.;};
 rejects([&]{(void)solve_scalar_diffusion_matrix_free_3d(q,opts());});
 auto o=opts();o.preconditioner=PreconditionerType::IncompleteCholesky0;
 rejects([&]{(void)solve_scalar_diffusion_matrix_free_3d(p,o);});
 q=p;q.cell_diffusivity[0]=-1;rejects([&]{(void)solve_scalar_diffusion_matrix_free_3d(q,opts());});
 o=opts();o.max_iterations=1;o.relative_tolerance=1e-14;o.absolute_tolerance=1e-14;
 auto a=solve_scalar_diffusion_matrix_free_3d(p,o);
 TOXAL_REQUIRE(!a.forward.linear_solver.converged);
 TOXAL_REQUIRE(a.forward.linear_solver.iterations==1);
 TOXAL_REQUIRE(a.forward.linear_solver.residual_norm>0);
}
