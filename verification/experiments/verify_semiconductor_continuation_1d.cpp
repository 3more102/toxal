#include "toxal/physics/semiconductor_poisson_1d.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
using namespace toxal::physics;
constexpr double q=1.602176634e-19,kb=1.380649e-23,eps0=8.8541878128e-12;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::string path=argv[1];std::ofstream cases(path+"/cases.csv"),nodes(path+"/nodes.csv"),faces(path+"/faces.csv"),stages(path+"/stages.csv");
 if(!cases||!nodes||!faces||!stages)return 3;
 for(auto* f:{&cases,&nodes,&faces,&stages})*f<<std::setprecision(17);
 cases<<"id,family,kind,L,A,n,back,stage_cap,attempt_cap,budget,initial_step,min_step,growth,vt,ld,ni,length,left_target,right_target,direct_converged,direct_iters,direct_bt,direct_res,converged,fraction,total_iters,total_bt,stages,stop,last_res\n";
 nodes<<"id,node,x,target_doping,direct_V,last_V,n,p,charge\n";faces<<"id,face,field\n";
 stages<<"id,attempt,fraction,accepted,iters,backtracks,residual\n";
 std::size_t id=0;
 auto run=[&](int family,int kind,double L,double A,int n,int back,int control=0){
  SemiconductorPoisson1DProblem p;p.relative_permittivity=11.7;p.temperature_K=300;p.intrinsic_density_per_m3=1e16;
  const double ni=p.intrinsic_density_per_m3,vt=kb*p.temperature_K/q,ld=std::sqrt(eps0*p.relative_permittivity*vt/(2*q*ni));
  p.length_m=L*ld;
  for(int i=0;i<=n;++i){
   const double x=double(i)/n;double d=0.;
   if(kind==1)d=std::sinh(A)*std::tanh((x-.5)*20.);
   if(kind==2)d=std::sinh(A)*std::sin(4*std::numbers::pi*x);
   if(kind==3){const double u=A*std::sin(2*std::numbers::pi*x);d=std::sinh(u)+std::pow(2*std::numbers::pi/L,2)*u;}
   p.net_doping_per_m3.push_back(2*ni*d);
  }
  if(kind==0){p.left_potential_V=A*vt;p.right_potential_V=4*vt*std::atanh(std::tanh(A/4)*std::exp(-L));}
  if(kind==3){p.left_potential_V=0.;p.right_potential_V=0.;}
  SemiconductorPoisson1DOptions direct;direct.max_iterations=100;direct.max_backtracks=back;
  const auto a=solve_semiconductor_poisson_1d(p,direct);
  SemiconductorPoissonContinuation1DOptions o;o.stage_newton=direct;o.stage_newton.max_iterations=20;o.initial_fraction_step=.5;o.max_total_newton_iterations=100;
  if(control==1){o.stage_newton.max_iterations=3;o.initial_fraction_step=1.;o.max_total_newton_iterations=500;o.max_stage_attempts=256;}
  if(control==2){o.initial_fraction_step=.25;o.max_stage_attempts=1;}
  if(control==3){o.initial_fraction_step=1.;o.max_total_newton_iterations=1;}
  if(control==4){o.initial_fraction_step=1.;o.minimum_fraction_step=.75;o.stage_newton.max_iterations=1;}
  const auto r=solve_semiconductor_poisson_continuation_1d(p,o);
  const auto& b=r.last_accepted_solution;
  const double nan=std::numeric_limits<double>::quiet_NaN();
  cases<<id<<','<<family<<','<<kind<<','<<L<<','<<A<<','<<n<<','<<back<<','<<o.stage_newton.max_iterations<<','<<o.max_stage_attempts<<','<<o.max_total_newton_iterations<<','<<o.initial_fraction_step<<','<<o.minimum_fraction_step<<','<<o.step_growth<<','<<b.thermal_voltage_V<<','<<b.intrinsic_debye_length_m<<','<<ni<<','<<p.length_m<<','<<p.left_potential_V.value_or(nan)<<','<<p.right_potential_V.value_or(nan)<<','<<a.converged<<','<<a.newton_iterations<<','<<a.line_search_backtracks<<','<<a.normalized_residual<<','<<r.converged<<','<<r.reached_fraction<<','<<r.total_newton_iterations<<','<<r.total_line_search_backtracks<<','<<r.stages.size()<<','<<static_cast<int>(r.stop_reason)<<','<<b.normalized_residual<<'\n';
  for(std::size_t i=0;i<b.potential_V.size();++i)nodes<<id<<','<<i<<','<<b.coordinates_m[i]<<','<<p.net_doping_per_m3[i]<<','<<a.potential_V[i]<<','<<b.potential_V[i]<<','<<b.electron_density_per_m3[i]<<','<<b.hole_density_per_m3[i]<<','<<b.charge_C_per_m3[i]<<'\n';
  for(std::size_t i=0;i<b.face_electric_field_V_per_m.size();++i)faces<<id<<','<<i<<','<<b.face_electric_field_V_per_m[i]<<'\n';
  for(std::size_t i=0;i<r.stages.size();++i){const auto& s=r.stages[i];stages<<id<<','<<i<<','<<s.attempted_fraction<<','<<s.accepted<<','<<s.newton_iterations<<','<<s.line_search_backtracks<<','<<s.normalized_residual<<'\n';}
  ++id;
 };
 for(int kind:{0,1,2})for(double L:{10.,20.,40.,80.})for(double A:{14.,16.,18.,20.})for(int n:{16,32,64,128})for(int back:{1,2})run(0,kind,L,A,n,back);
 for(double A:{6.,12.,18.})for(int n:{64,128,256,512,1024,2048})run(1,0,10,A,n,4);
 for(double A:{1.,3.,6.})for(double L:{8.,16.})for(int n:{32,64,128,256})run(2,3,L,A,n,4);
 for(int kind:{1,2})for(double A:{3.,6.,8.})for(int n:{64,128,256,512})run(3,kind,10,A,n,4);
 for(double A:{6.,12.,18.})run(4,0,10,A,64,1,1);
 run(5,0,10,6,64,1,2);run(5,0,10,6,64,1,3);run(5,0,10,6,64,1,4);
 std::cout<<"native direct/continuation cases "<<id<<'\n';
}
