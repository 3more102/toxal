#include "test_framework.hpp"
#include "radiative_steady_heat_2d_fixture.hpp"
#include <cmath>
#include <stdexcept>
using namespace radiative_fixture;
namespace {template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}}
TOXAL_TEST(radiative_steady_heat_surface_convection_limit){
 auto f=fixture(8,3,0);auto o=options();
 auto r=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,o);
 TOXAL_REQUIRE(r.status==RadiativeSteadyHeat2DStatus::Converged&&r.nonlinear_faces.size()==3);
 auto p=f.p;p.boundary[1]={HeatBoundaryKind::Convection,[](double,double){return 300.;},15.};
 auto ref=solve_steady_heat_2d(p,o.linear_solver);TOXAL_REQUIRE(ref.linear_solver.converged);
 for(size_t i=0;i<r.temperature_K.size();++i)TOXAL_REQUIRE_NEAR(r.temperature_K[i],ref.linear_solver.solution[i],2e-7);
 for(auto a:r.nonlinear_faces){TOXAL_REQUIRE(a.outward_radiative_W==0.);TOXAL_REQUIRE(std::abs(a.surface_balance_defect_W)<1e-11);}
}
TOXAL_TEST(radiative_steady_heat_nonlinear_slab_and_reverse){
 for(int kind:{1,2,3,4}){
  auto f=fixture(12,2,kind);auto r=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,options());
  TOXAL_REQUIRE(r.status==RadiativeSteadyHeat2DStatus::Converged);
  for(auto a:r.nonlinear_faces){
   TOXAL_REQUIRE(a.tangent_W_K>0&&std::abs(a.surface_balance_defect_W)<1e-10);
   if(kind==2)TOXAL_REQUIRE(a.outward_total_W<0&&a.surface_temperature_K>a.cell_temperature_K);
   else TOXAL_REQUIRE(a.outward_total_W>0&&a.surface_temperature_K<a.cell_temperature_K);
  }
  TOXAL_REQUIRE(r.max_cell_balance_defect_W<=r.history.back().residual_limit_W);
  TOXAL_REQUIRE(std::abs(r.signed_balance_defect_W)<1e-8);
 }
}
TOXAL_TEST(radiative_steady_heat_failed_states_no_qualified_fields){
 auto f=fixture(5,4,6);auto o=options();
 auto r=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,o);
 TOXAL_REQUIRE(r.status==RadiativeSteadyHeat2DStatus::Converged&&r.nonlinear_faces.size()==9);
 auto q=o;q.maximum_newton_steps=0;auto fail=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,q);
 TOXAL_REQUIRE(fail.status==RadiativeSteadyHeat2DStatus::NewtonLimit&&fail.temperature_K.empty()&&fail.nonlinear_faces.empty());
 q=o;q.maximum_face_iterations=1;fail=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,q);
 TOXAL_REQUIRE(fail.status==RadiativeSteadyHeat2DStatus::FaceResolutionFailure&&fail.temperature_K.empty());
 q=o;q.linear_solver.max_iterations=1;fail=solve_radiative_steady_heat_2d(f.p,f.law,f.initial,q);
 TOXAL_REQUIRE(fail.status==RadiativeSteadyHeat2DStatus::LinearFailure&&fail.x_face_heat_W.empty());
 auto bad=f;bad.law[1]->emissivity=1.1;TOXAL_REQUIRE(rejects([&]{(void)solve_radiative_steady_heat_2d(bad.p,bad.law,bad.initial,o);}));
 bad=f;bad.p.boundary[1].value=[](double,double){return 0.;};TOXAL_REQUIRE(rejects([&]{(void)solve_radiative_steady_heat_2d(bad.p,bad.law,bad.initial,o);}));
 bad=f;bad.initial[0]=0.;TOXAL_REQUIRE(rejects([&]{(void)solve_radiative_steady_heat_2d(bad.p,bad.law,bad.initial,o);}));
 auto hot=fixture(4,1,5);std::fill(hot.p.source_W_m3.begin(),hot.p.source_W_m3.end(),1e10);
 q=o;q.maximum_temperature_K=430.;fail=solve_radiative_steady_heat_2d(hot.p,hot.law,hot.initial,q);
 TOXAL_REQUIRE(fail.status!=RadiativeSteadyHeat2DStatus::Converged&&fail.temperature_K.empty());
}
TOXAL_TEST(radiative_steady_heat_nonlinear_only_anchor_and_opposing_exchange){
 SteadyHeat2DProblem p;p.nx=1;p.ny=1;p.width_m=.02;p.height_m=.01;p.depth_m=.01;p.conductivity_W_m_K={1.};
 std::array<std::optional<ConvectionRadiationBoundary2D>,4> law;
 law[1]=ConvectionRadiationBoundary2D{10.,.8,340.,280.};
 auto r=solve_radiative_steady_heat_2d(p,law,std::vector<double>{300.},options());
 TOXAL_REQUIRE(r.status==RadiativeSteadyHeat2DStatus::Converged&&r.nonlinear_faces.size()==1);
 auto f=r.nonlinear_faces[0];
 TOXAL_REQUIRE(f.surface_temperature_K>280.&&f.surface_temperature_K<340.);
 TOXAL_REQUIRE(f.outward_convective_W<0&&f.outward_radiative_W>0&&std::abs(f.outward_total_W)<1e-10);
 TOXAL_REQUIRE_NEAR(f.cell_temperature_K,f.surface_temperature_K,1e-7);
 law[1]=ConvectionRadiationBoundary2D{0.,.8,340.,280.};
 r=solve_radiative_steady_heat_2d(p,law,std::vector<double>{300.},options());
 TOXAL_REQUIRE(r.status==RadiativeSteadyHeat2DStatus::Converged);
 TOXAL_REQUIRE_NEAR(r.temperature_K[0],280.,2e-6);
 law[1]=ConvectionRadiationBoundary2D{0.,0.,340.,280.};
 TOXAL_REQUIRE(rejects([&]{(void)solve_radiative_steady_heat_2d(p,law,std::vector<double>{300.},options());}));
}
