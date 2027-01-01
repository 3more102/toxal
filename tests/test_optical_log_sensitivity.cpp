#include "toxal/physics/optical_log_sensitivity.hpp"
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
  for(double width:{0.,.25,1.,10000.}){
   std::array<Layer,1>a{{{1.,width*w}}};
   const auto r=normal_log_thickness_sensitivity(w,1,1,a,0);
   require(std::abs(r.log_transmittance_derivative)<1e-13&&std::abs(r.transmission_phase_derivative-1)<1e-13&&std::abs(r.reflection_derivative)<1e-13,"matched thickness derivative");
  }
  std::array<Layer,1>opaque{{{Complex{1.3,4.},10000*w}}};
  auto r=normal_log_thickness_sensitivity(w,1,2,opaque,0);
  require(std::abs(r.log_transmittance_derivative+8)<1e-13&&std::abs(r.transmission_phase_derivative-1.3)<1e-13&&std::abs(r.reflection_derivative)<1e-13,"opaque attenuation slope");
  std::array<Layer,1>zero{{{1e-20,0.}}};
  r=normal_log_thickness_sensitivity(w,1,1,zero,0);
  require(std::abs(r.reflection_derivative-Complex{0,-.5})<1e-13&&std::abs(r.transmission_phase_derivative-.5)<1e-13&&std::abs(r.log_transmittance_derivative)<1e-13,"zero-width near-zero-index right derivative");
  std::array<Layer,3>a{{{Complex{1.4,.03},w*.2},{2.4,w*.35},{Complex{1.8,.1},w*.15}}};
  for(std::size_t j=0;j<a.size();++j){
   r=normal_log_thickness_sensitivity(w,1.2,1.8,a,j);
   auto lo=a,hi=a;double h=1e-5;
   lo[j].thickness_m-=h*w/(2*pi);hi[j].thickness_m+=h*w/(2*pi);
   auto l=normal_incidence_log_stack(w,1.2,1.8,lo),u=normal_incidence_log_stack(w,1.2,1.8,hi);
   require(std::abs(r.log_transmittance_derivative-(u.log_transmittance-l.log_transmittance)/(2*h))<1e-8,"finite-difference log normal check");
   require(std::abs(r.reflection_derivative-(u.reflection-l.reflection)/(2*h))<1e-8,"finite-difference reflection check");
   require(std::abs(r.reflectance_derivative-(u.reflectance-l.reflectance)/(2*h))<1e-8,"finite-difference reflectance check");
  }
  bool invalid=false;try{(void)normal_log_thickness_sensitivity(w,1,1,a,3);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"invalid selected index");
  std::cout<<"10 log thickness sensitivity test cases passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
