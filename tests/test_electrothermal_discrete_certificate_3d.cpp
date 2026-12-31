#include "test_framework.hpp"
#include "electrothermal_reduced_fixture.hpp"
#include "toxal/physics/electrothermal_discrete_certificate_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <cfenv>
#include <cmath>
using namespace electrothermal_reduced_fixture;
namespace {
double diff(std::span<const double>a,std::span<const double>b){long double s=0.;for(std::size_t i=0;i<a.size();++i){const long double d=a[i]-b[i];s+=d*d;}return std::sqrt(static_cast<double>(s));}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
std::vector<double> thermal_for_trial(const ElectrothermalReducedCoupon3D&p,const ElectrothermalReducedParameters3D&q,std::span<const double> v){
 auto prob=make_affine_electrothermal_problem_3d(p,q);auto& t=prob.thermal;
 if(t.cell_source.empty())t.cell_source.assign(p.mesh.elements.size(),0.);
 for(std::size_t e=0;e<p.mesh.elements.size();++e){
  const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,e);
  const auto&nodes=p.mesh.elements[e];std::array<double,3>d{};
  for(unsigned a=1;a<4;++a)for(unsigned k=0;k<3;++k)d[k]+=(v[nodes[a]]-v[nodes[0]])*g.gradients[a][k];
  double sq=0.;for(auto x:d)sq+=x*x;t.cell_source[e]+=prob.electrical.cell_diffusivity[e]*sq;
 }
 return fem::solve_scalar_diffusion_3d(t,options().thermal_solver).values;
}
}
TOXAL_TEST(coupled_certificate_high_and_low_rank_heldout){
 const auto p=coupon(4,true);const auto q=heldout_point(2),q2=heldout_point(5);
 const auto high=train_electrothermal_reduced_basis_3d(p,training(),options());const auto low=train_electrothermal_reduced_basis_3d(p,training(8),options(2,3));
 for(const auto& par:{q,q2}){
  auto full=solve_one_way_electrothermal_3d(make_affine_electrothermal_problem_3d(p,par),options().electrical_solver,options().thermal_solver);
  for(bool hi:{true,false}){
   auto trial=(hi?high:low).predict(par);
   auto r=certify_electrothermal_trial_3d(p,par,trial.trial_voltage_V,trial.trial_temperature_rise_K,.001,.05);
   TOXAL_REQUIRE(r.bounds.has_value());const auto&b=*r.bounds;
   TOXAL_REQUIRE(b.voltage_l2_error_upper_V+1e-10>=diff(trial.trial_voltage_V,full.electrical_solution.values));
   TOXAL_REQUIRE(b.temperature_l2_error_upper_K+1e-10>=diff(trial.trial_temperature_rise_K,full.thermal_solution.values));
   TOXAL_REQUIRE(r.status==(hi?ElectrothermalDiscreteCertificateStatus3D::WithinBothTolerances:ElectrothermalDiscreteCertificateStatus3D::AboveTolerance));
  }
 }
}
TOXAL_TEST(coupled_certificate_does_not_pass_wrong_voltage_with_solved_thermal_field){
 const auto p=coupon(3);const auto q=heldout_point(4);
 auto full=solve_one_way_electrothermal_3d(make_affine_electrothermal_problem_3d(p,q),options().electrical_solver,options().thermal_solver);
 auto v=full.electrical_solution.values;std::vector<bool> fixed(v.size());
 for(const auto& c:p.normalized_electrical_constraints)fixed[c.node]=true;
 for(std::size_t i=0;i<v.size();++i)if(!fixed[i])v[i]+=.01*std::sin(static_cast<double>(i));
 auto t=thermal_for_trial(p,q,v);
 auto r=certify_electrothermal_trial_3d(p,q,v,t,100.,.01);
 TOXAL_REQUIRE(r.bounds.has_value());const auto&b=*r.bounds;
 TOXAL_REQUIRE(b.thermal_trial_residual_upper_W/b.thermal_coercivity_lower_W_per_K<.01);
 TOXAL_REQUIRE(b.coupled_joule_free_load_l2_error_upper_W>0.&&b.temperature_l2_error_upper_K>.01);
 TOXAL_REQUIRE(r.status==ElectrothermalDiscreteCertificateStatus3D::AboveTolerance);
 TOXAL_REQUIRE(b.temperature_l2_error_upper_K>=diff(t,full.thermal_solution.values));
}
TOXAL_TEST(coupled_certificate_zero_boundary_rounding_controls){
 auto p=coupon(2);auto q=heldout_point(0);q.drive_voltage_V=0.;q.base_heat_weights={0.,0.};
 std::vector<double>z(p.mesh.nodes.size());auto r=certify_electrothermal_trial_3d(p,q,z,z,1e-12,1e-12);
 TOXAL_REQUIRE(r.status==ElectrothermalDiscreteCertificateStatus3D::WithinBothTolerances&&r.bounds.has_value());
 TOXAL_REQUIRE(r.bounds->voltage_l2_error_upper_V==0.&&r.bounds->temperature_l2_error_upper_K==0.);
 auto bad=z;bad[p.thermal_fixed_nodes[0]]=1.;
 TOXAL_REQUIRE(rejects([&]{(void)certify_electrothermal_trial_3d(p,q,z,bad,1.,1.);}));
 TOXAL_REQUIRE(rejects([&]{(void)certify_electrothermal_trial_3d(p,q,bad,z,1.,1.);}));
 const auto old=std::fegetround();if(std::fesetround(FE_UPWARD)==0){
  const auto unavailable=certify_electrothermal_trial_3d(p,q,z,z,1.,1.);
  std::fesetround(old);
  TOXAL_REQUIRE(unavailable.status==ElectrothermalDiscreteCertificateStatus3D::Unavailable&&!unavailable.bounds.has_value());
 }
}
TOXAL_TEST(coupled_certificate_rejects_unanchored_component){
 auto p=coupon(2);const auto old=p.mesh;const auto n=old.nodes.size();
 for(auto a:old.nodes){a.x+=.1;p.mesh.nodes.push_back(a);}
 for(auto a:old.elements){for(auto& i:a)i+=n;p.mesh.elements.push_back(a);}
 for(auto* modes:{&p.electrical_modes_S_m,&p.thermal_modes_W_m_K,&p.base_heat_modes_W_m3})
  for(auto& a:*modes){const auto copy=a;a.insert(a.end(),copy.begin(),copy.end());}
 auto q=heldout_point(0);q.drive_voltage_V=0.;q.base_heat_weights={0.,0.};
 std::vector<double>z(p.mesh.nodes.size());auto r=certify_electrothermal_trial_3d(p,q,z,z,1.,1.);
 TOXAL_REQUIRE(r.status==ElectrothermalDiscreteCertificateStatus3D::Unavailable&&!r.bounds.has_value());
}
