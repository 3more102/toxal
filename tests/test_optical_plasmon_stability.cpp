#include "toxal/physics/optics.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double wave=650e-9,k=2*std::numbers::pi_v<double>/wave;
  for(double ed:{1.,2.25,9.})for(double contrast:{10.,1e4,1e8,1e16,1e30,1e100,1e250}){
   const double m=ed*contrast;auto spp=planar_surface_plasmon(wave,ed,{-m,0});
   const double kd=k*(ed/std::sqrt(m-ed)),km=k*(m/std::sqrt(m-ed));
   require(std::abs(spp.dielectric_decay_per_m.real()/kd-1)<2e-13,"lossless light-line dielectric decay");
   require(std::abs(spp.metal_decay_per_m.real()/km-1)<2e-13,"lossless metal decay");
   require(std::isinf(spp.intensity_propagation_length_m),"lossless infinite modeled propagation");
   require(spp.beta_per_m.imag()==0.,"lossless beta phase");
  }
  for(double contrast:{1e8,1e16,1e30,1e100})for(double loss:{1e-8,.01,.2}){
   const Complex em{-contrast,contrast*loss};
   const auto s=planar_surface_plasmon(wave,1.,em);
   const Complex residual=s.dielectric_decay_per_m+s.metal_decay_per_m/em;
   require(std::abs(residual)/std::abs(s.dielectric_decay_per_m)<2e-13,"scaled interface boundary relation");
   require(s.beta_per_m.imag()>0&&s.intensity_propagation_length_m>0,"passive attenuation preserved");
   require(std::abs(s.intensity_propagation_length_m*s.beta_per_m.imag()-.5)<1e-13,"intensity attenuation identity");
  }
  // At Re(em)=-2*ed the metal imaginary decay scales cubically in
  // small loss. Direct complex multiplication cancels its leading terms.
  for(double eta:{1e-4,1e-8,1e-12}){
   const auto s=planar_surface_plasmon(wave,1.,{-2.,eta});
   const long double m=std::hypot(1.0L,static_cast<long double>(eta));
   const long double u=std::sqrt((m+1.0L)/2);
   const long double expected=-k*(static_cast<long double>(eta)/(2*u*m))*
       (static_cast<long double>(eta)*eta/(m+1));
   require(s.metal_decay_per_m.imag()<0&&
       std::abs(s.metal_decay_per_m.imag()/expected-1)<2e-13,
       "near-cancellation metal imaginary component");
  }
  auto extreme=planar_surface_plasmon(wave,1e150,{-4e150,1e149});
  require(std::isfinite(extreme.beta_per_m.real())&&extreme.dielectric_decay_per_m.real()>0,
          "finite representable propagation despite raw product overflow");
  bool rejected=false;try{(void)planar_surface_plasmon(wave,1.,{-1.,0});}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"original bound branch condition retained");
  rejected=false;try{(void)planar_surface_plasmon(wave,1.,{-10.,-.001});}catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"gain rejected");
  std::cout<<"21 lossless contrasts, 12 lossy contrasts, 3 metal-cancellation checks, 1 overflow stress and 2 invalid controls passed\n";return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
