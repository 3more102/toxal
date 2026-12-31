#include "test_framework.hpp"
#include "toxal/physics/nonlinear_electrothermal_3d.hpp"
#include <cmath>
#include <algorithm>
using namespace toxal::physics;
using namespace toxal::fem;
namespace {
NonlinearElectrothermal3DProblem resistor(double voltage,double alpha,std::size_t nx=8){
 const auto box=make_box_mesh_3d(0,1,0,.2,0,.2,nx,2,2);
 NonlinearElectrothermal3DProblem p;p.base.electrical.mesh=box.mesh;p.base.thermal.mesh=box.mesh;
 p.base.electrical.cell_diffusivity.assign(box.mesh.elements.size(),2.);
 p.base.thermal.cell_diffusivity.assign(box.mesh.elements.size(),4.);
 p.conductivity_scale=[alpha](double t){return std::exp(-alpha*(t-300.));};
 for(std::size_t i=0;i<box.mesh.nodes.size();++i){
  double x=box.mesh.nodes[i].x;
  if(x==0.||x==1.){
   p.base.electrical.dirichlet_constraints.push_back({i,x==0.?0.:voltage});
   p.base.thermal.dirichlet_constraints.push_back({i,300.});
  }
 }
 return p;
}
template<class F>bool rejects(F&&f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(electrothermal_aitken_bounded_and_same_converged_solution){
 auto p=resistor(40.,.08);
 NonlinearElectrothermal3DOptions fixed;fixed.max_iterations=160;fixed.relaxation=.35;
 fixed.absolute_tolerance_kelvin=1e-7;fixed.relative_tolerance=0;
 auto a=solve_nonlinear_electrothermal_3d(p,fixed);
 auto dynamic=fixed;dynamic.relaxation=1.;dynamic.minimum_relaxation=.05;dynamic.aitken_relaxation=true;
 auto b=solve_nonlinear_electrothermal_3d(p,dynamic);
 TOXAL_REQUIRE(a.converged);TOXAL_REQUIRE(b.converged);
 TOXAL_REQUIRE(b.max_fixed_point_residual_kelvin<=dynamic.absolute_tolerance_kelvin);
 TOXAL_REQUIRE(b.iterations<a.iterations);
 TOXAL_REQUIRE_NEAR(a.fields.total_joule_power_watts,b.fields.total_joule_power_watts,1e-6);
 for(std::size_t i=0;i<a.fields.thermal_solution.values.size();++i)
  TOXAL_REQUIRE_NEAR(a.fields.thermal_solution.values[i],b.fields.thermal_solution.values[i],1e-6);
 for(std::size_t i=0;i+1<b.history.size();++i){
  TOXAL_REQUIRE(b.history[i].relaxation_applied>=dynamic.minimum_relaxation);
  TOXAL_REQUIRE(b.history[i].relaxation_applied<=dynamic.relaxation);
 }
 TOXAL_REQUIRE_NEAR(b.history.back().relaxation_applied,0.,0.);
 TOXAL_REQUIRE(b.history.size()==b.iterations);
}
TOXAL_TEST(electrothermal_aitken_options_and_cap){
 auto p=resistor(20.,.03);
 NonlinearElectrothermal3DOptions o;o.aitken_relaxation=true;o.minimum_relaxation=.1;
 o.adaptive_relaxation=true;TOXAL_REQUIRE(rejects([&]{(void)solve_nonlinear_electrothermal_3d(p,o);}));
 o.adaptive_relaxation=false;o.minimum_relaxation=0.;
 TOXAL_REQUIRE(rejects([&]{(void)solve_nonlinear_electrothermal_3d(p,o);}));
 o.minimum_relaxation=.1;o.max_iterations=1;
 auto b=solve_nonlinear_electrothermal_3d(p,o);
 TOXAL_REQUIRE(!b.converged);TOXAL_REQUIRE(b.iterations==1);TOXAL_REQUIRE_NEAR(b.history.back().relaxation_applied,0.,0.);
}
TOXAL_TEST(electrothermal_aitken_second_step_matches_independent_secant){
 auto p=resistor(30.,.08,4);
 NonlinearElectrothermal3DOptions o;o.relaxation=1.;o.minimum_relaxation=.05;
 o.aitken_relaxation=true;o.absolute_tolerance_kelvin=1e-10;o.relative_tolerance=0.;
 o.max_iterations=1;auto a=solve_nonlinear_electrothermal_3d(p,o);
 o.max_iterations=2;auto b=solve_nonlinear_electrothermal_3d(p,o);
 double numerator=0.,denominator=0.;
 for(std::size_t i=0;i<a.last_temperature_iterate.size();++i){
  const double p0=a.fields.thermal_solution.values[i]-a.last_temperature_iterate[i];
  const double p1=b.fields.thermal_solution.values[i]-b.last_temperature_iterate[i];
  const double delta=p1-p0;numerator+=p0*delta;denominator+=delta*delta;
 }
 const double expected=std::clamp(-numerator/denominator,o.minimum_relaxation,o.relaxation);
 o.max_iterations=3;auto c=solve_nonlinear_electrothermal_3d(p,o);
 TOXAL_REQUIRE_NEAR(c.history[1].relaxation_applied,expected,2e-14);
 TOXAL_REQUIRE_NEAR(c.history.back().relaxation_applied,0.,0.);
}
