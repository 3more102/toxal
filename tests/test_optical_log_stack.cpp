#include "toxal/physics/optical_log_stack.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool q,const char* m){if(!q)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  auto r=normal_incidence_log_stack(w,1,2.5,{});
  require(std::abs(r.log_transmittance-std::log(4.*2.5/(3.5*3.5)))<1e-14,"bare interface log power");
  require(std::abs(r.transmission_phase_rad)<1e-14,"bare interface phase");
  std::array<Layer,1> same{{{1.,w*.375}}};
  r=normal_incidence_log_stack(w,1,1,same);
  require(std::abs(r.log_transmittance)<1e-14&&std::abs(r.transmission_phase_rad-.75*pi)<1e-14,"matched phase");
  std::array<Layer,1> thick{{{Complex{1,2},1000*w}}};
  r=normal_incidence_log_stack(w,1,1,thick);
  const Complex n=thick[0].index,t=4.*n/((1.+n)*(1.+n));
  const double expected=2*std::log(std::abs(t))-4*pi*2*1000;
  require(r.transmittance==0&&std::abs(r.log_transmittance-expected)<1e-10,"opaque finite log power");
  require(normal_incidence_stack(w,1,1,thick).transmittance==0,"baseline opaque regression");
  std::array<Layer,1> tiny{{{1e-20,w*.25}}};
  r=normal_incidence_log_stack(w,1,1,tiny);
  require(std::abs(r.log_transmittance-std::log(4./(4+pi*pi/4)))<1e-13,"removable zero-index limit");
  std::vector<Layer> bragg;
  for(int i=0;i<100;++i){bragg.push_back({2.,w/8});bragg.push_back({1.,w/4});}
  r=normal_incidence_log_stack(w,1,1,bragg);
  const double m=100*std::log(2.);
  require(std::abs(r.log_transmittance-(std::log(4.)-2*m-2*std::log1p(std::exp(-2*m))))<1e-11,"exact quarterwave stack");
  std::array<Layer,2> asymmetric{{{Complex{1.4,.01},.2*w},{Complex{2.4,.2},.9*w}}};
  auto f=normal_incidence_log_stack(w,1.2,2.1,asymmetric);
  std::swap(asymmetric[0],asymmetric[1]);
  auto b=normal_incidence_log_stack(w,2.1,1.2,asymmetric);
  require(std::abs(f.log_transmittance-b.log_transmittance)<1e-13,"reciprocity normal power");
  bool invalid=false;try{std::array<Layer,1>a{{{1.,1e9*w}}};(void)normal_incidence_log_stack(w,1,1,a);}catch(const std::domain_error&){invalid=true;}
  require(invalid,"phase range fail closed");
  invalid=false;try{std::array<Layer,1>a{{{Complex{1,-.1},w}}};(void)normal_incidence_log_stack(w,1,1,a);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"gain unsupported");
  std::cout<<"8 log stack test groups passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
