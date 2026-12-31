#include "test_framework.hpp"
#include "toxal/fem/thermal_layout_optimization_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
using namespace toxal::fem;
namespace {
struct Model{ScalarDiffusion3DProblem p;std::vector<double>w;ThermalLayoutOptimizationOptions3D o;};
Model model(unsigned n){
 auto b=make_box_mesh_3d(0,1,0,.5,0,.25,n,n,n);Model m;m.p.mesh=b.mesh;m.w.resize(b.mesh.nodes.size());
 m.p.cell_source.assign(b.mesh.elements.size(),20);
 for(std::size_t e=0;e<b.mesh.elements.size();++e){
  auto t=b.mesh.elements[e];double x=0;
  for(auto i:t)x+=b.mesh.nodes[i].x/4;
  m.o.cell_groups.push_back(std::min<std::size_t>(n-1,static_cast<std::size_t>(x*n)));
  double v=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(b.mesh,e).signed_jacobian_determinant)/6;
  for(auto i:t)m.w[i]+=v/(4*.125);
 }
 for(auto face:b.boundary_faces){
  bool left=true;for(auto i:face)left&=b.mesh.nodes[i].x==0;
  if(left)m.p.dirichlet_faces.push_back({face,[](double,double,double){return 300.;}});
 }
 m.o.low_conductivity=1;m.o.high_conductivity=8;m.o.material_volume_fraction=.5;
 m.o.max_iterations=40;m.o.projected_tolerance=1e-5;m.o.record_trial_designs=true;
 return m;
}
void validate_trace(const ThermalLayoutOptimizationResult3D&r,double budget){
 double last=std::numeric_limits<double>::infinity();std::size_t accepted=0;
 for(const auto&t:r.trials){
  TOXAL_REQUIRE(t.group_fractions.size()==r.group_volume_weights.size());
  const auto vol=std::inner_product(t.group_fractions.begin(),t.group_fractions.end(),r.group_volume_weights.begin(),0.);
  TOXAL_REQUIRE_NEAR(vol,budget,1e-12);TOXAL_REQUIRE_NEAR(t.volume_fraction,budget,1e-12);
  for(double x:t.group_fractions)TOXAL_REQUIRE(x>=0&&x<=1);
  if(t.accepted){TOXAL_REQUIRE(t.objective<last);last=t.objective;++accepted;}
 }
 TOXAL_REQUIRE(accepted==r.accepted_steps+1&&r.evaluations==r.trials.size());
 TOXAL_REQUIRE_NEAR(last,r.sensitivity.objective,1e-12);
}
template<class F>bool rejects(F&&f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(thermal_layout_grouped_descent_is_monotone_and_physically_feasible){
 auto m=model(3);
 const auto r=optimize_thermal_layout_3d(m.p,m.w,m.o,
     {10000,1e-13,1e-12,toxal::linalg::PreconditionerType::IncompleteCholesky0});
 validate_trace(r,.5);
 TOXAL_REQUIRE(r.stop_reason==ThermalLayoutStop3D::ProjectedStationary);
 TOXAL_REQUIRE(r.projected_residual<=m.o.projected_tolerance);
 TOXAL_REQUIRE(r.accepted_steps>0);
 TOXAL_REQUIRE(r.sensitivity.objective<r.trials.front().objective-.01);
 TOXAL_REQUIRE(r.group_fractions.size()==3);
 TOXAL_REQUIRE(r.group_fractions[0]>r.group_fractions[1]&&r.group_fractions[1]>r.group_fractions[2]);
 TOXAL_REQUIRE(r.cell_fractions.size()==m.p.mesh.elements.size());
}
TOXAL_TEST(thermal_layout_unequal_group_volumes_and_iteration_limit){
 auto m=model(2);m.o.cell_groups.assign(m.p.mesh.elements.size(),1);
 for(std::size_t e=0;e<3;++e)m.o.cell_groups[e]=0;
 m.o.material_volume_fraction=.3;m.o.max_iterations=1;
 const auto r=optimize_thermal_layout_3d(m.p,m.w,m.o);
 validate_trace(r,.3);
 TOXAL_REQUIRE_NEAR(r.group_volume_weights[0],3./48.,1e-14);
 TOXAL_REQUIRE_NEAR(r.group_volume_weights[1],45./48.,1e-14);
 TOXAL_REQUIRE(r.accepted_steps<=1);
}
TOXAL_TEST(thermal_layout_zero_full_budget_zero_objective_and_invalid_inputs){
 auto m=model(2);
 for(double budget:{0.,1.}){
  m.o.material_volume_fraction=budget;
  auto r=optimize_thermal_layout_3d(m.p,m.w,m.o);
  validate_trace(r,budget);TOXAL_REQUIRE(r.accepted_steps==0&&r.stop_reason==ThermalLayoutStop3D::ProjectedStationary);
  TOXAL_REQUIRE(std::all_of(r.cell_fractions.begin(),r.cell_fractions.end(),[&](double v){return v==budget;}));
 }
 m.o.material_volume_fraction=.5;std::fill(m.w.begin(),m.w.end(),0);
 auto r=optimize_thermal_layout_3d(m.p,m.w,m.o);
 TOXAL_REQUIRE(r.accepted_steps==0&&r.projected_residual==0);
 auto o=m.o;o.material_volume_fraction=1.1;
 TOXAL_REQUIRE(rejects([&]{(void)optimize_thermal_layout_3d(m.p,m.w,o);}));
 o=m.o;o.initial_group_fractions={0.,0.};
 TOXAL_REQUIRE(rejects([&]{(void)optimize_thermal_layout_3d(m.p,m.w,o);}));
 o=m.o;o.cell_groups.assign(m.p.mesh.elements.size(),1);
 TOXAL_REQUIRE(rejects([&]{(void)optimize_thermal_layout_3d(m.p,m.w,o);}));
 auto p=m.p;p.diffusivity=[](double,double,double){return 1.;};
 TOXAL_REQUIRE(rejects([&]{(void)optimize_thermal_layout_3d(p,m.w,m.o);}));
 p=m.p;p.dirichlet_faces.clear();
 TOXAL_REQUIRE(rejects([&]{(void)optimize_thermal_layout_3d(p,m.w,m.o);}));
}
