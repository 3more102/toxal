#include "toxal/physics/optical_oblique_log_sensitivity.hpp"
#include "toxal/physics/optical_log_sensitivity.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  for(auto p:{Polarization::te,Polarization::tm}){
   std::array<Layer,2>a{{{Complex{1.4,.03},w*.3},{Complex{2.1,.2},w*.2}}};
   auto n=normal_log_thickness_sensitivity(w,1.2,1.8,a,0);
   auto r=oblique_log_thickness_sensitivity(w,1.2,1.8,0,p,a,0);
   require(r.log_power_defined&&r.tangential_phase_defined&&std::abs(n.log_transmittance_derivative-r.log_transmittance_derivative)<1e-12&&std::abs(n.reflection_derivative-r.reflection_derivative)<1e-12,"normal derivative limit");
   r=oblique_log_thickness_sensitivity(w,2,1,1,p,a,1);
   require(r.exit_kind==ExitWaveKind::Critical&&!r.log_power_defined&&r.log_transmittance_derivative==0&&r.tangential_phase_defined==(p==Polarization::te),"critical derivative validity");
   r=oblique_log_thickness_sensitivity(w,2,1,1.5,p,a,1);
   require(r.exit_kind==ExitWaveKind::Evanescent&&!r.log_power_defined&&r.tangential_phase_defined,"evanescent derivative validity");
   std::array<Layer,1> barrier{{{1.,1000*w}}};
   r=oblique_log_thickness_sensitivity(w,2,2,1.5,p,barrier,0);
   require(r.log_power_defined&&std::abs(r.log_transmittance_derivative+2*std::sqrt(1.25))<1e-12,"opaque evanescent barrier slope");
   std::array<Layer,1> critical{{{1.,0.}}};
   r=oblique_log_thickness_sensitivity(w,2,2,1,p,critical,0);
   const double yi=p==Polarization::te?std::sqrt(3.):4/std::sqrt(3.);
   const Complex expected=p==Polarization::te?Complex{0,-yi/2}:Complex{0,1/(2*yi)};
   require(std::abs(r.reflection_derivative-expected)<1e-12&&std::abs(r.log_transmittance_derivative)<1e-12,"critical internal zero-width tangent");
   a[0].index=1.; // exact critical internal, positive width
   r=oblique_log_thickness_sensitivity(w,2,2,1,p,a,0);
   auto lo=a,hi=a;const double h=1e-5;lo[0].thickness_m-=h*w/(2*pi);hi[0].thickness_m+=h*w/(2*pi);
   const auto lr=oblique_incidence_log_stack(w,2,2,1,p,lo),hr=oblique_incidence_log_stack(w,2,2,1,p,hi);
   require(std::abs(r.log_transmittance_derivative-(hr.log_transmittance-lr.log_transmittance)/(2*h))<1e-8&&std::abs(r.reflection_derivative-(hr.reflection-lr.reflection)/(2*h))<1e-8,"critical internal positive-width finite difference");
  }
  std::cout<<"12 oblique log thickness derivative groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
