#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <vector>
#include <cmath>
#include <stdexcept>
#include <iostream>
#include <limits>
using namespace toxal::optics;
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
int main(){try{
 size_t n=64;double dx=20e-9,dt=.6*dx/optical_speed_of_light;
 std::vector<double> e(n),h(n),p(n),v(n),eps(n,2.0);
 for(size_t i=0;i<n;i++){e[i]=std::cos(.21*i);h[i]=.2*std::sin(.21*i);}
 std::vector<LorentzDielectric1D> m(n,{2.,0.,0.,0.});
 auto a=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,100);
 auto old=solve_optical_fdtd_1d_periodic(dx,dt,eps,e,h,100);
 req(a.electric==old.electric&&a.scaled_magnetic_half==old.scaled_magnetic_half&&a.initial_modified_energy==old.initial_modified_energy&&a.final_modified_energy==old.final_modified_energy,"exact nondispersive control");
 for(double gamma:{0.,1e13,2e15})for(double d:{.01,.5,5.,1e3}){
  for(size_t i=0;i<n;i++)m[i]={2.+double(i%3)*.2,i%5?.4:0.,2*d/dt,gamma};
  auto r=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,1000);
  req(std::abs(r.final_modified_energy+r.dissipated_energy-r.initial_modified_energy)<1e-11*r.initial_modified_energy,"passive energy ledger");
  req(r.dissipated_energy>=0,"nonnegative loss");
  auto x=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,123);
  auto y=solve_lorentz_fdtd_1d_periodic(dx,dt,m,x.electric,x.scaled_magnetic_half,x.polarization,x.scaled_polarization_velocity,877);
  req(y.electric==r.electric&&y.scaled_magnetic_half==r.scaled_magnetic_half&&y.polarization==r.polarization&&y.scaled_polarization_velocity==r.scaled_polarization_velocity,"exact restart");
 }

 auto zero=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,0);
 req(zero.electric==e&&zero.scaled_magnetic_half==h&&zero.polarization==p&&zero.scaled_polarization_velocity==v&&zero.initial_modified_energy==zero.final_modified_energy&&zero.dissipated_energy==0,"zero step");
 const auto ecopy=e,hcopy=h,pcopy=p,vcopy=v;
 (void)solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,17);
 req(e==ecopy&&h==hcopy&&p==pcopy&&v==vcopy,"immutable input");
 bool rejected=false;try{(void)solve_lorentz_fdtd_1d_periodic(dx,dx/optical_speed_of_light*3,m,e,h,p,v,1);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"strict CFL");
 m[0].strength=-1;rejected=false;try{(void)solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,1);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"negative strength");
 m[0]={2.,0.,0.,0.};p[0]=1;rejected=false;try{(void)solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,1);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"zero-strength incompatible state");

 p[0]=0;
 for(auto bad:{LorentzDielectric1D{2.,.3,0.,0.},LorentzDielectric1D{2.,.3,1e15,-1.},LorentzDielectric1D{0.,.3,1e15,0.},LorentzDielectric1D{2.,std::numeric_limits<double>::quiet_NaN(),1e15,0.}}){
  m[0]=bad;rejected=false;try{(void)solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,1);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"invalid material");
 }
 m[0]={2.,.3,1e15,0.};
 rejected=false;try{(void)solve_lorentz_fdtd_1d_periodic(dx,dt,m,std::span<const double>{e.data(),n-1},h,p,v,1);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"bad state extent");
 std::cout<<"23 native passive Lorentz material/restart/CFL controls passed\n";
}catch(const std::exception& ex){std::cerr<<ex.what()<<"\n";return 1;}}
