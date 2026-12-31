#include "toxal/physics/semiconductor_drift_diffusion_1d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::physics;
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
SemiconductorDriftDiffusion1DProblem problem(size_t n,int type,double bias){
 SemiconductorDriftDiffusion1DProblem p{10e-6,11.7,300,1e16,.135,.048,std::vector<double>(n),0,bias};
 for(size_t i=0;i<n;i++){double x=double(i)/(n-1);p.net_doping_per_m3[i]=type==0?1e20:type==1?1e20*std::tanh((x-.5)*12):1e20*(x-.5)*2;}
 return p;
}
int main(){try{
 constexpr double q=1.602176634e-19;
 for(double bias:{-.1,-.001,0.,.001,.1}){
  auto p=problem(65,0,bias);auto r=solve_semiconductor_drift_diffusion_1d(p);
  req(r.converged,"uniform Ohmic solution");
  double n0=(1e20+std::hypot(1e20,2e16))/2,p0=1e32/n0;
  double expected=-q*(p.electron_mobility_m2_Vs*n0+p.hole_mobility_m2_Vs*p0)*bias/p.length_m;
  req(std::abs(r.total_current_A_m2-expected)<1e-9*std::max(1.,std::abs(expected)),"exact uniform current");
  for(size_t i=0;i<65;i++){req(std::abs(r.electron_density_per_m3[i]/n0-1)<1e-10,"uniform density n");req(std::abs(r.hole_density_per_m3[i]/p0-1)<1e-10,"uniform density p");}
 }
 for(int type:{1,2})for(double bias:{-.1,0.,.1}){
  auto p=problem(65,type,bias);auto r=solve_semiconductor_drift_diffusion_1d(p);
  req(r.converged&&r.normalized_poisson_residual<1e-9&&r.normalized_current_balance_error<1e-8&&r.normalized_charge_balance_error<1e-8,"coupled SG target");
  if(bias==0){req(r.electron_current_A_m2==0&&r.hole_current_A_m2==0,"exact equilibrium currents");}
 }
 auto p=problem(65,1,-.3);SemiconductorDriftDiffusion1DOptions cap;cap.max_gummel_iterations=1;auto r=solve_semiconductor_drift_diffusion_1d(p,cap);
 req(!r.converged&&r.coordinates_m.empty()&&r.electron_density_per_m3.empty(),"failed target not returned");
 bool bad=false;p.right_bias_V=1;try{(void)solve_semiconductor_drift_diffusion_1d(p);}catch(const std::invalid_argument&){bad=true;}req(bad,"bias range");
 p=problem(65,1,0);p.hole_mobility_m2_Vs=0;bad=false;try{(void)solve_semiconductor_drift_diffusion_1d(p);}catch(const std::invalid_argument&){bad=true;}req(bad,"invalid mobility");
 p=problem(2,1,0);bad=false;try{(void)solve_semiconductor_drift_diffusion_1d(p);}catch(const std::invalid_argument&){bad=true;}req(bad,"mesh bound");
 std::cout<<"15 native steady SG drift-diffusion equilibrium/current/coupling/rejection controls passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
