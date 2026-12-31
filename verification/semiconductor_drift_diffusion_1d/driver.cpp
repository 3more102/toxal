#include "toxal/physics/semiconductor_drift_diffusion_1d.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
using namespace toxal::physics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);int id=0;
 auto run=[&](int kind,size_t n,double left,double right,size_t cap=100){
  SemiconductorDriftDiffusion1DProblem p{10e-6,11.7,300,1e16,.135,.048,std::vector<double>(n),left,right};
  for(size_t i=0;i<n;i++){double x=double(i)/(n-1);p.net_doping_per_m3[i]=kind==0?1e20:kind==1?1e20*std::tanh(12*(x-.5)):kind==2?1e20*(x-.5)*2:1e20*((x>.5)-(x<.5));}
  SemiconductorDriftDiffusion1DOptions o;o.max_gummel_iterations=cap;
  auto start=std::chrono::steady_clock::now();auto r=solve_semiconductor_drift_diffusion_1d(p,o);
  double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(argc>1){std::cout<<id++<<","<<n<<","<<r.gummel_iterations<<","<<r.poisson_iterations<<","<<elapsed<<"\n";return;}
  std::cout<<"R,"<<id<<","<<kind<<","<<n<<","<<left<<","<<right<<","<<cap<<","<<r.converged<<","<<static_cast<int>(r.stop_reason)<<","<<r.gummel_iterations<<","<<r.poisson_iterations<<","<<r.line_search_backtracks<<","<<r.normalized_poisson_residual<<","<<r.normalized_current_balance_error<<","<<r.normalized_charge_balance_error<<","<<r.thermal_voltage_V<<","<<r.electron_current_A_m2<<","<<r.hole_current_A_m2<<","<<r.total_current_A_m2<<","<<r.left_terminal_charge_C_m2<<","<<r.right_terminal_charge_C_m2<<","<<r.charge_balance_defect_C_m2<<","<<r.maximum_electron_current_deviation_A_m2<<","<<r.maximum_hole_current_deviation_A_m2<<"\n";
  for(size_t i=0;i<n;i++){std::cout<<"D,"<<id<<","<<i<<","<<p.net_doping_per_m3[i]<<"\n";}
  if(r.converged){
   for(size_t i=0;i<n;i++)std::cout<<"V,"<<id<<","<<i<<","<<r.coordinates_m[i]<<","<<r.potential_V[i]<<","<<r.electron_density_per_m3[i]<<","<<r.hole_density_per_m3[i]<<"\n";
   for(size_t i=0;i+1<n;i++)std::cout<<"F,"<<id<<","<<i<<","<<r.face_electric_field_V_per_m[i]<<","<<r.face_electron_current_A_m2[i]<<","<<r.face_hole_current_A_m2[i]<<"\n";
  }else if(!r.coordinates_m.empty()||!r.potential_V.empty())throw std::runtime_error("failed output leaked target");
  id++;
 };
 for(size_t n:{33,129})for(double v:{-.2,-.001,0.,.001,.2})run(0,n,0,v);
 for(size_t n:{33,65,129,257,1025})for(double v:{-.15,0.,.15})run(1,n,0,v);
 for(size_t n:{33,65,129,257})for(double v:{-.1,.1})run(2,n,0,v);
 for(size_t n:{65,129})for(double v:{-.25,.25})run(3,n,0,v);
 for(double v:{-1e-5,1e-5})run(1,129,0,v);
 run(1,129,.05,.05);run(1,65,0,-.3,1);
 run(1,129,0,-.45);run(1,129,0,.45);
}
