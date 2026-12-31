#include "toxal/physics/optics.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool passed,const char* msg){if(!passed)throw std::runtime_error(msg);}
int main(){
 try{
  constexpr double wave=650e-9, pi=std::numbers::pi_v<double>;
  using C=Complex;
  for(double ni:{.8,1.,1.5})for(double nt:{1.,2.3})for(double width:{.03,.25,1.,3.})for(double n:{1e-8,1e-12,1e-16,1e-20}){
   std::array<Layer,1> layers{{{C(n,0),width*wave}}};
   auto v=normal_incidence_stack(wave,ni,nt,layers);
   // Exact epsilon->0 limit (nonzero indices in test approximate it).
   C e=1.-C(0,nt*2*pi*width);
   C d(0,nt);
   C t=2./(e+d/C(0,ni)),r=t*e-1.;
   require(std::abs(v.reflection-r)<2e-11,"small-index reflection disagrees with zero-permittivity analytic limit");
   require(std::abs(v.transmission-t)<2e-11,"small-index transmission disagrees with zero-permittivity analytic limit");
   require(std::abs(v.reflectance+v.transmittance-1.)<2e-12,"lossless power balance");
  }
  // A zero-width index layer remains transparent in the existing API.
  std::array<Layer,1> zero_width{{{C(1e-20,0),0}}};
  auto empty=normal_incidence_stack(wave,1.,1.5,{});
  auto zero=normal_incidence_stack(wave,1.,1.5,zero_width);
  require(zero.reflection==empty.reflection && zero.transmission==empty.transmission,"zero width invariant");
  bool rejected=false;
  try{std::array<Layer,1> zeros{{{C{},wave}}};(void)normal_incidence_stack(wave,1.,1.,zeros);}
  catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"original exact-zero index rejection");
  // Thick absorbing layer in conjunction with a near-zero index must remain passive.
  std::array<Layer,2> absorbing{{{C(1e-18,1e-18),.2*wave},{C(1.8,.4),1000*wave}}};
  auto thick=normal_incidence_stack(wave,1.,1.,absorbing);
  require(std::isfinite(thick.reflectance)&&thick.transmittance>=0&&thick.absorptance>=-1e-12,"scaled absorbing stack");
  std::cout<<"96 analytic small-index checks and 3 compatibility/passivity families passed\n";
  return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
