#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool v,const char* m){if(!v)throw std::runtime_error(m);}
int main(){
 try {
  constexpr double dx=10e-9;
  unsigned cases=0;
  for(double ep:{1.,2.25,4.})for(double C:{.3,.7,.95})for(double theta:{.1,.4,1.,2.})for(double yr:{0.,.5,1.,2.,100.}){
   const double dt=C*sqrt(ep)*dx/optical_speed_of_light,Y=yr*sqrt(ep);
   const double w=2*asin(C*sin(theta/2));
   const double r=(sqrt(ep)*cos(theta/2)-Y*cos(w/2))/(sqrt(ep)*cos(theta/2)+Y*cos(w/2));
   constexpr int N=96,steps=30;
   const auto e_at=[&](double j,double t){return cos(theta*(j-(N-1))-w*t)+r*cos(-theta*(j-(N-1))-w*t);};
   const auto h_at=[&](double j,double t){return sqrt(ep)*(cos(theta*(j-(N-1))-w*t)-r*cos(-theta*(j-(N-1))-w*t));};
   std::vector<double> eps(N,ep),e(N),h(N-1);
   for(int j=0;j<N;++j)e[j]=e_at(j,0);
   for(int j=0;j<N-1;++j)h[j]=h_at(j+.5,-.5);
   const auto result=solve_optical_fdtd_1d_open(dx,dt,eps,e,h,sqrt(ep),Y,steps);
   for(int j=N/2;j<N;++j)require(std::abs(result.electric[j]-e_at(j,steps))<2e-12,"discrete impedance E");
   for(int j=N/2;j<N-1;++j)require(std::abs(result.scaled_magnetic_half[j]-h_at(j+.5,steps-.5))<3e-12,"discrete impedance H");
   require(std::abs(result.initial_modified_energy-result.final_modified_energy-result.left_removed_energy-result.right_removed_energy)<2e-12*result.initial_modified_energy,"open modified energy ledger");
   auto a=solve_optical_fdtd_1d_open(dx,dt,eps,e,h,sqrt(ep),Y,11);
   auto b=solve_optical_fdtd_1d_open(dx,dt,eps,a.electric,a.scaled_magnetic_half,sqrt(ep),Y,steps-11);
   require(result.electric==b.electric&&result.scaled_magnetic_half==b.scaled_magnetic_half,"exact restart");
   require(std::abs(result.right_removed_energy-a.right_removed_energy-b.right_removed_energy)<1e-13*result.initial_modified_energy,"restart ledger");
   ++cases;
  }
  std::vector<double> ep{1.,4.,2.,9.},e{1.,-2.,3.,-.5},h{.5,1.,-2.};
  const double dt=.8*dx/optical_speed_of_light;
  const auto z=solve_optical_fdtd_1d_open(dx,dt,ep,e,h,0,0,0);
  require(z.electric==e&&z.scaled_magnetic_half==h&&z.left_removed_energy==0&&z.right_removed_energy==0,"zero steps");
  const auto closed=solve_optical_fdtd_1d_open(dx,dt,ep,e,h,0,0,5000);
  require(std::abs(closed.initial_modified_energy-closed.final_modified_energy)<1e-11*closed.initial_modified_energy,"reflective energy");
  const auto lossy=solve_optical_fdtd_1d_open(dx,dt,ep,e,h,1.,3.,5000);
  require(lossy.final_modified_energy<1e-20*lossy.initial_modified_energy,"damped heterogeneous interval");
  require(std::abs(lossy.initial_modified_energy-lossy.final_modified_energy-lossy.left_removed_energy-lossy.right_removed_energy)<1e-12*lossy.initial_modified_energy,"heterogeneous energy ledger");
  const std::vector<double> ep2{1.,1.},e2{1.,-1.},h2{0.};
  const auto two=solve_optical_fdtd_1d_open(dx,.999999*dx/optical_speed_of_light,ep2,e2,h2,0,0,4000);
  require(std::abs(two.initial_modified_energy-two.final_modified_energy)<1e-9*two.initial_modified_energy,"two node near Courant");
  const auto reject=[&](auto fun){try{fun();}catch(const std::invalid_argument&){return true;}return false;};
  for(double bad:{-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
   require(reject([&]{(void)solve_optical_fdtd_1d_open(dx,dt,ep,e,h,bad,1.,1);}),"invalid left Y");
   require(reject([&]{(void)solve_optical_fdtd_1d_open(dx,dt,ep,e,h,1.,bad,1);}),"invalid right Y");
  }
  require(reject([&]{(void)solve_optical_fdtd_1d_open(dx,dx/optical_speed_of_light,ep,e,h,1.,1.,1);}),"CFL equality");
  require(reject([&]{(void)solve_optical_fdtd_1d_open(dx,dt,ep,e,std::span(h).first(2),1.,1.,1);}),"bad shape");
  auto badh=h;badh[1]=std::numeric_limits<double>::infinity();
  require(reject([&]{(void)solve_optical_fdtd_1d_open(dx,dt,ep,e,badh,1.,1.,1);}),"bad field");
  std::cout<<cases<<" discrete reflection/restart/energy cases plus 13 edge controls passed\n";
  return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
