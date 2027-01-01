#pragma once
#include "radiative_steady_heat_2d_fixture.hpp"
#include "toxal/fvm/radiative_continuation_2d.hpp"
namespace continuation_fixture {
using namespace radiative_fixture;
struct PathFixture{
 Fixture target;
 SteadyHeat2DProblem spatial;
 RadiativeContinuationLoad2D start,end;
 std::vector<double> initial;
};
inline PathFixture path(unsigned nx,unsigned ny,int kind){
 PathFixture q;q.target=fixture(nx,ny,kind);q.spatial=q.target.p;q.spatial.source_W_m3.clear();
 q.end.source_W_m3=q.target.p.source_W_m3;q.start.nonlinear_sides=q.end.nonlinear_sides=q.target.law;
 for(auto& a:q.start.nonlinear_sides)if(a){a->convection_ambient_K=300.;a->radiation_ambient_K=300.;}
 for(size_t i=0;i<4;++i){
  if(!q.target.law[i]){
   q.start.linear_boundary_values[i]=q.target.p.boundary[i].kind==HeatBoundaryKind::OutwardFlux?0:300.;
   q.end.linear_boundary_values[i]=q.target.p.boundary[i].value?q.target.p.boundary[i].value(0,0):0.;
  }
  q.spatial.boundary[i].value={};
 }
 q.initial.assign(nx*ny,300.);return q;
}
inline RadiativeContinuationOptions2D controls(bool secant=true){
 RadiativeContinuationOptions2D o;o.corrector=options();o.corrector.maximum_newton_steps=2;
 o.initial_step=.5;o.maximum_step=.5;o.absolute_predictor_tolerance_K=8.;o.relative_predictor_tolerance=0.;
 o.use_secant_predictor=secant;o.maximum_native_attempts=256;o.retain_accepted_temperatures=true;return o;
}
inline PathFixture range_path(){
 auto q=path(6,3,5);q.end.linear_boundary_values[0]=300.;
 std::fill(q.end.source_W_m3.begin(),q.end.source_W_m3.end(),1e7);return q;
}
}
