#include "test_framework.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
using namespace toxal::fem;
namespace {
ScalarDiffusion3DProblem wall(unsigned n){
 auto b=make_box_mesh_3d(0,1,0,.5,0,.25,n,n,n);ScalarDiffusion3DProblem p;p.mesh=b.mesh;
 p.cell_diffusivity.assign(p.mesh.elements.size(),2);p.cell_source.assign(p.mesh.elements.size(),20);
 for(const auto&f:b.boundary_faces){
  bool left=true,right=true;for(auto i:f){left&=b.mesh.nodes[i].x==0;right&=b.mesh.nodes[i].x==1;}
  if(left||right)p.dirichlet_faces.push_back({f,[left](double,double,double){return left?300.:310.;}});
 }return p;
}
std::vector<double> weights(const ScalarDiffusion3DProblem&p){
 std::vector<double>w(p.mesh.nodes.size());
 for(std::size_t e=0;e<p.mesh.elements.size();++e){
  auto v=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,e).signed_jacobian_determinant)/6;
  for(auto i:p.mesh.elements[e])w[i]+=v/(4*.125);
 }return w;
}
double J(const ScalarDiffusion3DProblem&p,const std::vector<double>&w){
 const auto r=solve_scalar_diffusion_3d(p,{10000,1e-13,1e-12,toxal::linalg::PreconditionerType::IncompleteCholesky0});
 TOXAL_REQUIRE(r.linear_solver.converged);
 return std::inner_product(w.begin(),w.end(),r.values.begin(),0.);
}
template<class F>bool rejects(F&&f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(diffusion_sensitivity_single_operator_and_exact_homogeneous_scaling){
 auto p=wall(4);const auto w=weights(p);
 auto r=solve_scalar_diffusion_sensitivity_3d(p,w,{10000,1e-13,1e-12,toxal::linalg::PreconditionerType::IncompleteCholesky0});
 TOXAL_REQUIRE(r.forward.linear_solver.converged&&r.adjoint.converged&&r.ic0_factor_builds==1);
 TOXAL_REQUIRE_NEAR(r.objective,J(p,w),1e-10);
 const auto dk=std::accumulate(r.d_objective_d_cell_diffusivity.begin(),r.d_objective_d_cell_diffusivity.end(),0.);
 const auto dq=std::accumulate(r.d_objective_d_cell_source.begin(),r.d_objective_d_cell_source.end(),0.);
 TOXAL_REQUIRE_NEAR(dk,-(r.objective-305)/2,1e-8);
 TOXAL_REQUIRE_NEAR(dq,(r.objective-305)/20,1e-8);
 // Nonzero fixed boundary values retained in the gradient. A single-cell
 // conductivity perturbation changes the fixed-column RHS as well.
 const std::size_t e=5;double h=1e-4;
 auto plus=p,minus=p;plus.cell_diffusivity[e]+=h;minus.cell_diffusivity[e]-=h;
 TOXAL_REQUIRE_NEAR(r.d_objective_d_cell_diffusivity[e],(J(plus,w)-J(minus,w))/(2*h),1e-8);
 plus=p;minus=p;plus.cell_source[e]+=h;minus.cell_source[e]-=h;
 TOXAL_REQUIRE_NEAR(r.d_objective_d_cell_source[e],(J(plus,w)-J(minus,w))/(2*h),1e-8);
 for(const auto&f:p.dirichlet_faces)for(auto i:f.face)TOXAL_REQUIRE(r.adjoint.solution[i]==0);
}
TOXAL_TEST(diffusion_sensitivity_robin_anchor_and_zero_objective){
 auto p=wall(2);p.dirichlet_faces.clear();
 for(const auto&f:extract_boundary_faces_3d(p.mesh)){
  bool right=true;for(auto i:f)right&=p.mesh.nodes[i].x==1;
  if(right)p.robin_faces.push_back({f,[](double,double,double){return 5.;},[](double,double,double){return 300.;}});
 }
 auto w=weights(p);auto r=solve_scalar_diffusion_sensitivity_3d(p,w);
 const auto total=std::accumulate(r.d_objective_d_cell_source.begin(),r.d_objective_d_cell_source.end(),0.);
 auto plus=p,minus=p;for(auto&q:plus.cell_source)q+=1e-3;for(auto&q:minus.cell_source)q-=1e-3;
 TOXAL_REQUIRE_NEAR(total,(J(plus,w)-J(minus,w))/(2e-3),1e-7);
 std::fill(w.begin(),w.end(),0);r=solve_scalar_diffusion_sensitivity_3d(p,w);
 TOXAL_REQUIRE(r.objective==0.&&r.adjoint.iterations==0);
 for(double q:r.d_objective_d_cell_source)TOXAL_REQUIRE(q==0);
 for(double k:r.d_objective_d_cell_diffusivity)TOXAL_REQUIRE(k==0);
}
TOXAL_TEST(diffusion_sensitivity_rejects_unanchored_material_weight_and_iteration_failures){
 auto p=wall(2);auto w=weights(p);
 auto b=p;b.dirichlet_faces.clear();std::fill(b.cell_source.begin(),b.cell_source.end(),0);
 TOXAL_REQUIRE(rejects([&]{(void)solve_scalar_diffusion_sensitivity_3d(b,w);}));
 b=p;b.cell_diffusivity.clear();b.diffusivity=[](double,double,double){return 2.;};
 TOXAL_REQUIRE(rejects([&]{(void)solve_scalar_diffusion_sensitivity_3d(b,w);}));
 TOXAL_REQUIRE(rejects([&]{(void)solve_scalar_diffusion_sensitivity_3d(p,{});}));
 auto invalid=w;invalid[0]=std::numeric_limits<double>::quiet_NaN();
 TOXAL_REQUIRE(rejects([&]{(void)solve_scalar_diffusion_sensitivity_3d(p,invalid);}));
 toxal::linalg::SolverOptions cap{1,1e-14,1e-14,toxal::linalg::PreconditionerType::None};
 TOXAL_REQUIRE(rejects([&]{(void)solve_scalar_diffusion_sensitivity_3d(p,w,cap);}));
 // Entirely fixed problem: objective depends on the prescribed values only.
 b=wall(1);b.dirichlet_faces.clear();
 for(std::size_t i=0;i<b.mesh.nodes.size();++i)b.dirichlet_constraints.push_back({i,300.+i});
 const auto fixed=solve_scalar_diffusion_sensitivity_3d(b,weights(b));
 for(double q:fixed.d_objective_d_cell_source)TOXAL_REQUIRE(q==0);
 for(double k:fixed.d_objective_d_cell_diffusivity)TOXAL_REQUIRE(k==0);
}
