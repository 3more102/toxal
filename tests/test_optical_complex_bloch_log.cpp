#include "toxal/physics/optical_complex_bloch_log.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  std::array<Layer,1>a{{{Complex{1.3,.2},w*.2}}};
  auto r=solve_optical_complex_bloch_log(w,a);
  require(r.status==ComplexBlochStatus::Decaying&&std::abs(*r.attenuation_per_period-2*pi*.2*.2)<1e-13&&std::abs(*r.multiplier_phase_rad-2*pi*1.3*.2)<1e-13,"homogeneous absorbing multiplier");
  a[0]={Complex{1.3,4.},10000*w};r=solve_optical_complex_bloch_log(w,a);
  require(r.status==ComplexBlochStatus::Decaying&&!r.half_trace&&std::abs(*r.attenuation_per_period-2*pi*4*10000)<1e-9,"opaque cell overflow avoided");
  a[0]={1.,w*.125};r=solve_optical_complex_bloch_log(w,a);
  require(r.status==ComplexBlochStatus::NeutralFolded&&std::abs(*r.multiplier_phase_rad-pi/4)<1e-13&&*r.attenuation_per_period==0,"lossless neutral");
  a[0]={1.,w*.5};r=solve_optical_complex_bloch_log(w,a);
  require(r.status==ComplexBlochStatus::EdgeNeighborhood&&!r.attenuation_per_period,"lossless edge abstention");
  a[0]={Complex{0.,2.},w*.4};r=solve_optical_complex_bloch_log(w,a);
  require(r.status==ComplexBlochStatus::Decaying&&std::abs(*r.attenuation_per_period-2*pi*2*.4)<1e-13,"lossless evanescent multiplier");
  std::vector<Layer>b;for(int j=0;j<20;++j){b.push_back({3.6,w/(4*3.6)});b.push_back({1.4,w/(4*1.4)});}
  r=solve_optical_complex_bloch_log(w,b);
  require(r.status==ComplexBlochStatus::Decaying&&std::abs(*r.attenuation_per_period-20*std::log(3.6/1.4))<1e-11,"lossless periodic contrast");
  bool invalid=false;try{a[0]={Complex{1.,-.1},w};(void)solve_optical_complex_bloch_log(w,a);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"active cell unsupported");
  std::cout<<"7 complex Bloch log test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
