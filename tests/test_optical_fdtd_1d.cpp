#include "toxal/physics/optical_fdtd_1d.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double pi=std::numbers::pi_v<double>;
  constexpr double dx=10e-9;
  for(double eps:{1.,2.25,4.})for(double courant:{.3,.7,.95})for(int mode:{1,3,7}){
   constexpr std::size_t n=64;const double dt=courant*std::sqrt(eps)*dx/optical_speed_of_light;
   const double s=optical_speed_of_light*dt/dx,p=2*pi*mode/n;
   const double omega_dt=2*std::asin(s*std::sin(p/2)/std::sqrt(eps));
   std::vector<double> material(n,eps),e(n),g(n);
   for(std::size_t i=0;i<n;++i){e[i]=std::cos(p*i);g[i]=std::sqrt(eps)*std::cos(p*(i+.5)+omega_dt/2);}
   constexpr std::size_t steps=317;
   auto r=solve_optical_fdtd_1d_periodic(dx,dt,material,e,g,steps);
   for(std::size_t i=0;i<n;++i){
    require(std::abs(r.electric[i]-std::cos(p*i-steps*omega_dt))<2e-12,"Yee analytic electric");
    require(std::abs(r.scaled_magnetic_half[i]-std::sqrt(eps)*std::cos(p*(i+.5)-(steps-.5)*omega_dt))<3e-12,"Yee analytic magnetic");
   }
   require(std::abs(r.final_modified_energy-r.initial_modified_energy)<2e-12*r.initial_modified_energy,"modified energy conservation");
   auto a=solve_optical_fdtd_1d_periodic(dx,dt,material,e,g,100);
   auto b=solve_optical_fdtd_1d_periodic(dx,dt,material,a.electric,a.scaled_magnetic_half,217);
   require(r.electric==b.electric&&r.scaled_magnetic_half==b.scaled_magnetic_half,"exact restart");
  }
  // Nonuniform positive permittivity, exact zero-step and constant state.
  std::vector<double> eps{1,4,2,9},e(4,2),g(4,-1);
  auto empty=solve_optical_fdtd_1d_periodic(dx,.8*dx/optical_speed_of_light,eps,e,g,0);
  require(empty.electric==e&&empty.scaled_magnetic_half==g,"zero step");
  auto constant=solve_optical_fdtd_1d_periodic(dx,.8*dx/optical_speed_of_light,eps,e,g,500);
  require(constant.electric==e&&constant.scaled_magnetic_half==g,"constant fields");
  for(double dt:{0.,-1.,dx/optical_speed_of_light,1.01*dx/optical_speed_of_light,
                 std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
   bool rejected=false;try{(void)solve_optical_fdtd_1d_periodic(dx,dt,eps,e,g,1);}catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"strict Courant or finite dt validation");
  }
  for(double bad:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
   auto invalid=eps;invalid[2]=bad;bool rejected=false;
   try{(void)solve_optical_fdtd_1d_periodic(dx,.5*dx/optical_speed_of_light,invalid,e,g,1);}catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"invalid permittivity validation");
  }
  bool rejected=false;try{(void)solve_optical_fdtd_1d_periodic(dx,.5*dx/optical_speed_of_light,eps,std::span(e).first(3),g,1);}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"inconsistent extent");
  rejected=false;auto bad=e;bad[0]=std::numeric_limits<double>::quiet_NaN();
  try{(void)solve_optical_fdtd_1d_periodic(dx,.5*dx/optical_speed_of_light,eps,bad,g,1);}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"invalid source field");
  // Very near the Courant boundary the positive-square form remains
  // nonnegative and rejects a time step based on the wrong (slow) material.
  std::vector<double> edge_eps(64,1.),edge_e(64),edge_h(64,0.);
  for(unsigned i=0;i<edge_e.size();++i)edge_e[i]=i%2?-1.:1.;
  auto edge=solve_optical_fdtd_1d_periodic(dx,.999999*dx/optical_speed_of_light,edge_eps,edge_e,edge_h,4096);
  require(edge.initial_modified_energy>0&&
    std::abs(edge.final_modified_energy-edge.initial_modified_energy)<1e-10*edge.initial_modified_energy,
    "near-Courant Nyquist state energy");
  rejected=false;
  try{(void)solve_optical_fdtd_1d_periodic(dx,1.5*dx/optical_speed_of_light,eps,e,g,1);}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"fastest material determines global Courant limit");
  for(double bad_dx:{0.,-1.,std::numeric_limits<double>::quiet_NaN()}){
   rejected=false;
   try{(void)solve_optical_fdtd_1d_periodic(bad_dx,.5*dx/optical_speed_of_light,eps,e,g,1);}catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"invalid dx");
  }
  rejected=false;
  try{(void)solve_optical_fdtd_1d_periodic(dx,.5*dx/optical_speed_of_light,
                 std::span(eps).first(1),std::span(e).first(1),std::span(g).first(1),1);}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"single-node ring rejected");
  std::cout<<"27 exact discrete modes, 27 restart/energy controls, 20 boundary/invalid checks passed\n";return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
