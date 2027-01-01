#include "toxal/physics/optical_coherent_absorption.hpp"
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
  auto r=normal_incidence_coherent_absorption(w,1,2,{});
  require(r.layers.empty()&&r.min_absorption==0&&r.max_absorption==0&&r.scattering_ledger_residual<1e-12,"bare reciprocal lossless");
  std::array<Layer,1> lossless{{{2.,w*.4}}};
  r=normal_incidence_coherent_absorption(w,1,1,lossless);
  require(r.total.left==0&&r.total.right==0&&r.total.cross==Complex{},"lossless Gram zero");
  std::array<Layer,1> symmetric{{{Complex{1.5,.2},w*.18}}};
  r=normal_incidence_coherent_absorption(w,1,1,symmetric);
  require(std::abs(r.total.left-r.total.right)<1e-13&&std::abs(r.total.cross.imag())<1e-13,"symmetric slab Gram");
  require(r.max_absorption>r.min_absorption&&std::abs(r.max_absorption-(r.total.left+std::abs(r.total.cross)))<1e-13,"coherent absorption channels");
  std::array<Layer,2>a{{{Complex{1.4,.01},w*.25},{Complex{2.4,.2},w*.35}}};
  r=normal_incidence_coherent_absorption(w,1.2,2.1,a);
  auto left=normal_incidence_layer_absorption_log(w,1.2,2.1,a);
  std::swap(a[0],a[1]);auto right=normal_incidence_layer_absorption_log(w,2.1,1.2,a);
  for(std::size_t j=0;j<a.size();++j)require(std::abs(r.layers[j].left-left.layers[j].absorbed_fraction)<1e-13&&std::abs(r.layers[j].right-right.layers[a.size()-1-j].absorbed_fraction)<1e-13,"directional diagonal");
  require(r.reciprocity_residual<1e-12&&r.scattering_ledger_residual<1e-12,"independent reciprocal energy closure");
  std::array<Layer,1> weak{{{Complex{1.5,1e-20},w*.1}}};
  r=normal_incidence_coherent_absorption(w,1,1,weak);
  require(r.total.left>0&&r.max_absorption>r.min_absorption&&r.min_absorption>=0,"weak coherent loss retained");
  std::array<Layer,1> opaque{{{Complex{1.3,4.},10000*w}}};
  r=normal_incidence_coherent_absorption(w,1,1,opaque);
  require(std::abs(r.total.cross)<1e-12&&std::abs(r.total.left-r.total.right)<1e-13&&std::abs(r.min_absorption-r.max_absorption)<1e-13,"opaque cross underflow");
  std::cout<<"8 coherent layer absorption test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
