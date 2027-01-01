#include "toxal/physics/optical_layer_absorption_log.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  auto r=normal_incidence_layer_absorption_log(w,1,1,{});
  require(r.layers.empty()&&r.summed_absorption==0&&std::abs(r.power_balance_residual)<1e-14,"empty stack");
  std::array<Layer,1> lossless{{{2.,w*.4}}};
  r=normal_incidence_layer_absorption_log(w,1,1,lossless);
  require(r.layers[0].absorbed_fraction==0&&std::isinf(r.layers[0].log_absorbed_fraction)&&r.layers[0].log_absorbed_fraction<0,"lossless zero absorption");
  std::array<Layer,1> weak{{{Complex{1.5,1e-20},w*.1}}};
  r=normal_incidence_layer_absorption_log(w,1,1,weak);
  require(r.layers[0].absorbed_fraction>0&&r.layers[0].absorbed_fraction<1e-18,"weak loss retained without flux subtraction");
  std::array<Layer,1> strong{{{Complex{1.3,4.},10000*w}}};
  r=normal_incidence_layer_absorption_log(w,1,1,strong);
  const double expect=4*1.3/((1+1.3)*(1+1.3)+16);
  require(std::abs(r.summed_absorption-expect)<1e-13,"opaque halfspace absorption");
  std::array<Layer,2> opaque{{{Complex{1.3,4.},10000*w},{Complex{1.5,.1},w*.2}}};
  r=normal_incidence_layer_absorption_log(w,1,1,opaque);
  require(r.layers[1].absorbed_fraction==0&&std::isfinite(r.layers[1].log_absorbed_fraction)&&r.layers[1].log_absorbed_fraction<-100000,"buried loss logarithm retained");
  std::array<Layer,1> tiny{{{Complex{1e-20,1e-20},w*.25}}};
  r=normal_incidence_layer_absorption_log(w,1,1,tiny);
  require(r.layers[0].absorbed_fraction>0&&r.layers[0].absorbed_fraction<1e-38,"near-zero index positive integral");
  std::array<Layer,3> mixed{{{Complex{1.4,.01},w*.25},{Complex{2.1,.4},0},{Complex{2.4,.2},w*.35}}};
  r=normal_incidence_layer_absorption_log(w,1.2,2.1,mixed);
  require(r.layers[0].absorbed_fraction>0&&r.layers[1].absorbed_fraction==0&&r.layers[2].absorbed_fraction>0,"layer ordering and zero width");
  require(std::abs(r.power_balance_residual)<1e-12,"independent power ledger");
  std::cout<<"8 layer absorption log groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
