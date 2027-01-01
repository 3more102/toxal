#include "toxal/physics/optical_oblique_layer_absorption_log.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  for(auto p:{Polarization::te,Polarization::tm}){
   std::array<Layer,2>a{{{Complex{1.4,.03},w*.3},{Complex{2.1,.2},w*.2}}};
   auto n=normal_incidence_layer_absorption_log(w,1.2,1.8,a);
   auto r=oblique_incidence_layer_absorption_log(w,1.2,1.8,0,p,a);
   require(std::abs(n.layers[0].log_absorbed_fraction-r.layers[0].log_absorbed_fraction)<1e-12&&std::abs(n.layers[1].log_absorbed_fraction-r.layers[1].log_absorbed_fraction)<1e-12,"normal limit");
   r=oblique_incidence_layer_absorption_log(w,2,1,1,p,a);
   require(r.response.exit_kind==ExitWaveKind::Critical&&r.response.transmittance==0&&r.summed_absorption>0&&std::abs(r.power_balance_residual)<1e-12,"critical exit loss");
   r=oblique_incidence_layer_absorption_log(w,2,1,1.5,p,a);
   require(r.response.exit_kind==ExitWaveKind::Evanescent&&r.response.transmittance==0&&r.summed_absorption>0&&std::abs(r.power_balance_residual)<1e-12,"evanescent exit loss");
   std::array<Layer,2> critical{{{1.,w*.25},{Complex{1.,1e-20},w*.4}}};
   r=oblique_incidence_layer_absorption_log(w,2,2,1,p,critical);
   require(r.layers[0].absorbed_fraction==0&&r.layers[1].absorbed_fraction>0&&r.layers[1].absorbed_fraction<1e-17,"exact critical internal and weak lossy neighbor");
   std::array<Layer,2> opaque{{{Complex{1.3,4.},10000*w},{Complex{1.5,.1},w*.2}}};
   r=oblique_incidence_layer_absorption_log(w,2,2,1.5,p,opaque);
   require(r.layers[1].absorbed_fraction==0&&std::isfinite(r.layers[1].log_absorbed_fraction),"buried absorption log");
   std::array<Layer,1> pure{{{Complex{0.,2.},w*.7}}};
   r=oblique_incidence_layer_absorption_log(w,2,2,1.5,p,pure);
   require(r.summed_absorption==0&&std::abs(r.power_balance_residual)<1e-12,"lossless evanescent internal no fictitious dissipation");
  }
  std::cout<<"12 oblique layer absorption test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
