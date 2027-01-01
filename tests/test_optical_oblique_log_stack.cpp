#include "toxal/physics/optical_oblique_log_stack.hpp"
#include "toxal/physics/optical_log_stack.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char* m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  for(auto p:{Polarization::te,Polarization::tm}){
   std::array<Layer,2>a{{{Complex{1.4,.03},w*.3},{2.1,w*.2}}};
   const auto n=normal_incidence_log_stack(w,1.2,1.8,a);
   auto r=oblique_incidence_log_stack(w,1.2,1.8,0,p,a);
   require(std::abs(n.log_transmittance-r.log_transmittance)<1e-12&&std::abs(n.reflection-r.reflection)<1e-12,"normal limit");
   r=oblique_incidence_log_stack(w,2,1,1,p,{});
   require(r.exit_kind==ExitWaveKind::Critical&&std::isinf(r.log_transmittance)&&r.log_transmittance<0&&r.transmittance==0,"critical normal flux");
   if(p==Polarization::te)require(r.phase_defined&&std::abs(r.log_tangential_amplitude-std::log(2.))<1e-14&&std::abs(r.reflection-Complex{1})<1e-14,"critical TE nonzero tangential field");
   else require(!r.phase_defined&&std::isinf(r.log_tangential_amplitude)&&r.log_tangential_amplitude<0&&std::abs(r.reflection+Complex{1})<1e-14,"critical TM zero tangential field");
   r=oblique_incidence_log_stack(w,2,1,1.5,p,{});
   require(r.exit_kind==ExitWaveKind::Evanescent&&r.transmittance==0&&r.phase_defined&&std::isfinite(r.log_tangential_amplitude)&&std::abs(r.reflectance-1)<1e-12,"evanescent exit");
   r=oblique_incidence_log_stack(w,2,1,std::nextafter(1.,0.),p,{});
   require(r.exit_kind==ExitWaveKind::Propagating&&std::isfinite(r.log_transmittance)&&r.transmittance>0,"near critical propagating");
   std::array<Layer,1> barrier{{{1.,1000*w}}};
   r=oblique_incidence_log_stack(w,2,2,1.5,p,barrier);
   require(r.exit_kind==ExitWaveKind::Propagating&&r.transmittance==0&&std::isfinite(r.log_transmittance)&&r.log_transmittance<-10000,"frustrated TIR underflow");
   std::array<Layer,1> critical{{{1.,w*.25}}};
   r=oblique_incidence_log_stack(w,2,2,1,p,critical);
   const double q=std::sqrt(3.),yi=p==Polarization::te?q:4/q,u=pi/2;
   const Complex E=p==Polarization::te?Complex{1,-u*yi}:Complex{1},H=p==Polarization::te?Complex{yi}:Complex{yi,-u};
   const Complex den=E+H/yi,t=2./den;
   require(std::abs(r.reflection-(E-H/yi)/den)<1e-12&&std::abs(r.log_transmittance-2*std::log(std::abs(t)))<1e-12,"critical layer removable limit");
  }
  bool invalid=false;try{(void)oblique_incidence_log_stack(w,1,1,1,Polarization::te,{});}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"incident cutoff rejected");
  std::cout<<"13 oblique logarithmic test groups passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
