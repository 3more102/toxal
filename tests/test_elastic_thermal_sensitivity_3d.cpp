#include "test_framework.hpp"
#include "toxal/physics/linear_elasticity_3d.hpp"
#include <limits>
#include <numeric>
using namespace toxal;
namespace {
physics::LinearElasticity3DProblem coupon() {
 physics::LinearElasticity3DProblem p;
 p.mesh=fem::make_box_mesh_3d(0,1,0,.25,0,.25,4,1,1).mesh;
 p.cell_materials.assign(p.mesh.elements.size(),{1200,.25});
 p.cell_thermal_expansion_per_kelvin.assign(p.mesh.elements.size(),.002);
 p.cell_temperature_change_kelvin.assign(p.mesh.elements.size(),5);
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)
  p.prescribed_displacements.push_back({i,{.1,0,0},{p.mesh.nodes[i].x==0,true,true}});
 return p;
}
std::vector<physics::ElasticVector3D> weights(const physics::LinearElasticity3DProblem& p) {
 std::vector<physics::ElasticVector3D>w(p.mesh.nodes.size());
 for(std::size_t i=0;i<w.size();++i) if(p.mesh.nodes[i].x==1)w[i][0]=.25;
 for(std::size_t i=0;i<w.size();++i) if(p.mesh.nodes[i].x==0)w[i][0]=.25;
 return w;
}
template<class E,class F>void rejects(F f){bool caught=false;try{f();}catch(const E&){caught=true;}TOXAL_REQUIRE(caught);}
}
TOXAL_TEST(elastic_thermal_adjoint_affine_coupon_and_nonzero_fixed_weights) {
 auto p=coupon();auto w=weights(p);
 const auto a=physics::solve_elastic_thermal_sensitivity_3d(p,w);
 auto ordinary=physics::solve_linear_elasticity_3d(p);
 TOXAL_REQUIRE(a.forward.displacement==ordinary.displacement);
 TOXAL_REQUIRE_NEAR(a.objective,.2+5./3*.01,1e-10);
 TOXAL_REQUIRE_NEAR(std::accumulate(a.d_objective_d_cell_temperature.begin(),a.d_objective_d_cell_temperature.end(),0.),5./3*.002,1e-10);
 TOXAL_REQUIRE_NEAR(std::accumulate(a.d_objective_d_cell_expansion.begin(),a.d_objective_d_cell_expansion.end(),0.),5./3*5,1e-8);
 for(std::size_t i=0;i<w.size();++i){auto x=p.mesh.nodes[i].x;
  TOXAL_REQUIRE(a.adjoint.solution[3*i+1]==0);
  TOXAL_REQUIRE(a.adjoint.solution[3*i+2]==0);
  if(x==0)TOXAL_REQUIRE(a.adjoint.solution[3*i]==0);
 }
}
TOXAL_TEST(elastic_thermal_adjoint_central_difference_all_cells) {
 auto p=coupon();auto w=weights(p);
 for(std::size_t e=0;e<p.mesh.elements.size();++e) {
  p.cell_thermal_expansion_per_kelvin[e]=(e%2?-.001:.002);
  p.cell_temperature_change_kelvin[e]=(e%3?5:-3);
 }
 linalg::SolverOptions o{1000,1e-12,1e-14,linalg::PreconditionerType::IncompleteCholesky0};
 auto a=physics::solve_elastic_thermal_sensitivity_3d(p,w,o);
 auto objective=[&](const auto& z){auto r=physics::solve_linear_elasticity_3d(z,o);double J=0;for(std::size_t i=0;i<w.size();++i)for(int j=0;j<3;++j)J+=w[i][j]*r.displacement[i][j];return J;};
 for(std::size_t e=0;e<p.mesh.elements.size();++e) {
  auto plus=p,minus=p;plus.cell_temperature_change_kelvin[e]+=.01;minus.cell_temperature_change_kelvin[e]-=.01;
  TOXAL_REQUIRE_NEAR(a.d_objective_d_cell_temperature[e],(objective(plus)-objective(minus))/.02,1e-9);
  plus=p;minus=p;plus.cell_thermal_expansion_per_kelvin[e]+=1e-5;minus.cell_thermal_expansion_per_kelvin[e]-=1e-5;
  TOXAL_REQUIRE_NEAR(a.d_objective_d_cell_expansion[e],(objective(plus)-objective(minus))/2e-5,1e-7);
 }
}
TOXAL_TEST(elastic_thermal_adjoint_zero_weights_and_all_fixed) {
 auto p=coupon();auto w=weights(p);
 auto z=physics::solve_elastic_thermal_sensitivity_3d(p,std::vector<physics::ElasticVector3D>(w.size()));
 TOXAL_REQUIRE(z.objective==0);
 for(auto x:z.d_objective_d_cell_temperature)TOXAL_REQUIRE(x==0);
 for(auto& c:p.prescribed_displacements)c.active={true,true,true};
 auto a=physics::solve_elastic_thermal_sensitivity_3d(p,w);
 TOXAL_REQUIRE_NEAR(a.objective,.2,1e-15);
 for(auto x:a.d_objective_d_cell_temperature)TOXAL_REQUIRE(x==0);
 for(auto x:a.d_objective_d_cell_expansion)TOXAL_REQUIRE(x==0);
}
TOXAL_TEST(elastic_thermal_adjoint_rejects_invalid_or_unconverged) {
 auto p=coupon();auto w=weights(p);
 auto bad=p;bad.cell_temperature_change_kelvin.clear();
 rejects<std::invalid_argument>([&]{(void)physics::solve_elastic_thermal_sensitivity_3d(bad,w);});
 auto v=w;v.pop_back();rejects<std::invalid_argument>([&]{(void)physics::solve_elastic_thermal_sensitivity_3d(p,v);});
 v=w;v[0][0]=std::numeric_limits<double>::infinity();rejects<std::invalid_argument>([&]{(void)physics::solve_elastic_thermal_sensitivity_3d(p,v);});
 linalg::SolverOptions low{1,1e-15,0,linalg::PreconditionerType::None};
 rejects<std::runtime_error>([&]{(void)physics::solve_elastic_thermal_sensitivity_3d(p,w,low);});
}
