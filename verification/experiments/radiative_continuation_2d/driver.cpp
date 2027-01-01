#include "../../../tests/radiative_continuation_fixture.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace continuation_fixture;
using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream s(out/"summary.csv"),cs(out/"cells.csv"),bs(out/"boundaries.csv"),as(out/"attempts.csv"),ac(out/"accepted.csv"),vf(out/"fields.csv"),tt(out/"timing.csv");
 for(auto*a:{&s,&cs,&bs,&as,&ac,&vf,&tt})*a<<std::setprecision(17);
 s<<"case,kind,nx,ny,width,height,depth,route,corrector_max,min_temp,max_temp,initial_step,min_step,max_step,abs_pred_tol,rel_pred_tol,direct_status,continuation_status,attempts,accepted,last_lambda\n";
 cs<<"case,cell,k,source_start,source_target\n";bs<<"case,side,type,film,linear_start,linear_target,nonlinear,h0,h1,e0,e1,ta0,ta1,tr0,tr1\n";
 as<<"case,attempt,lambda,step,predictor,decision,solver_status,range_fallback,defect,limit,residual,residual_limit,history_rows,linear_iterations\n";
 ac<<"case,accepted,lambda,generated,outward,balance,max_cell,cell_limit,max_surface_defect\n";
 vf<<"case,accepted,cell,T\n";tt<<"case,direct_seconds,continuation_seconds\n";
 unsigned id=0;
 auto work=[&](unsigned nx,unsigned ny,int kind,int route){
  auto f=route==3?range_path():path(nx,ny,kind);auto o=controls(route!=0);
  if(route==2){o.corrector.maximum_newton_steps=1;o.initial_step=.125;o.maximum_step=1.;o.growth_factor=4.;o.absolute_predictor_tolerance_K=100.;}
  if(route==3){o.corrector.maximum_temperature_K=330.;o.minimum_step=.001;}
  if(nx>8)for(auto& a:f.start.nonlinear_sides)if(a){a->film_W_m2_K=5.;a->emissivity=.2;}
  auto full_target=f.spatial;full_target.source_W_m3=f.end.source_W_m3;
  for(size_t j=0;j<4;++j)if(!f.end.nonlinear_sides[j]){double v=f.end.linear_boundary_values[j];full_target.boundary[j].value=[v](double,double){return v;};}
  auto start=Clock::now();auto direct=solve_radiative_steady_heat_2d(full_target,f.end.nonlinear_sides,f.initial,o.corrector);auto t1=Clock::now();
  auto r=continue_radiative_steady_heat_2d(f.spatial,f.start,f.end,f.initial,o);auto t2=Clock::now();
  tt<<id<<','<<std::chrono::duration<double>(t1-start).count()<<','<<std::chrono::duration<double>(t2-t1).count()<<'\n';
  if(route!=3&&r.status!=RadiativeContinuationStatus2D::TargetReached)throw std::runtime_error("Expected target path did not resolve.");
  if(route==3&&r.status==RadiativeContinuationStatus2D::TargetReached)throw std::runtime_error("Expected limited path unexpectedly reached.");
  auto&p=f.spatial;
  s<<id<<','<<kind<<','<<p.nx<<','<<p.ny<<','<<p.width_m<<','<<p.height_m<<','<<p.depth_m<<','<<route<<','<<o.corrector.maximum_newton_steps<<','<<o.corrector.minimum_temperature_K<<','<<o.corrector.maximum_temperature_K<<','<<o.initial_step<<','<<o.minimum_step<<','<<o.maximum_step<<','<<o.absolute_predictor_tolerance_K<<','<<o.relative_predictor_tolerance<<','<<int(direct.status)<<','<<int(r.status)<<','<<r.attempts.size()<<','<<r.accepted.size()<<','<<r.last_accepted_lambda.value_or(-1.)<<'\n';
  for(size_t i=0;i<p.conductivity_W_m_K.size();++i)cs<<id<<','<<i<<','<<p.conductivity_W_m_K[i]<<','<<(f.start.source_W_m3.empty()?0.:f.start.source_W_m3[i])<<','<<(f.end.source_W_m3.empty()?0.:f.end.source_W_m3[i])<<'\n';
  for(size_t i=0;i<4;++i){auto a=f.start.nonlinear_sides[i].value_or(ConvectionRadiationBoundary2D{}),b=f.end.nonlinear_sides[i].value_or(ConvectionRadiationBoundary2D{});
   bs<<id<<','<<i<<','<<int(p.boundary[i].kind)<<','<<p.boundary[i].film_W_m2_K<<','<<f.start.linear_boundary_values[i]<<','<<f.end.linear_boundary_values[i]<<','<<f.start.nonlinear_sides[i].has_value()<<','<<a.film_W_m2_K<<','<<b.film_W_m2_K<<','<<a.emissivity<<','<<b.emissivity<<','<<a.convection_ambient_K<<','<<b.convection_ambient_K<<','<<a.radiation_ambient_K<<','<<b.radiation_ambient_K<<'\n';}
  for(size_t i=0;i<r.attempts.size();++i){auto a=r.attempts[i];as<<id<<','<<i<<','<<a.lambda<<','<<a.step<<','<<int(a.predictor)<<','<<int(a.decision)<<','<<int(a.solver_status)<<','<<a.secant_out_of_range<<','<<a.corrected_prediction_defect_K.value_or(-1)<<','<<a.prediction_limit_K.value_or(-1)<<','<<a.last_cell_residual_W.value_or(-1)<<','<<a.last_residual_limit_W.value_or(-1)<<','<<a.corrector_history_rows<<','<<a.linear_iterations<<'\n';}
  for(size_t i=0;i<r.accepted.size();++i){auto a=r.accepted[i];
   ac<<id<<','<<i<<','<<a.lambda<<','<<a.generated_heat_W<<','<<a.outward_heat_W<<','<<a.signed_balance_defect_W<<','<<a.maximum_cell_residual_W<<','<<a.cell_residual_limit_W<<','<<a.maximum_surface_balance_defect_W<<'\n';
   for(size_t k=0;k<a.temperature_K.size();++k)vf<<id<<','<<i<<','<<k<<','<<a.temperature_K[k]<<'\n';
  }
  ++id;
 };
 for(int kind:{0,1,2,3,5,6})for(int route:{0,1})work(8,4,kind,route);
 for(int route:{0,1})work(24,12,6,route);
 work(8,4,2,2);work(6,3,5,3);
 std::cout<<id<<" actual continuation trajectories\n";
}
