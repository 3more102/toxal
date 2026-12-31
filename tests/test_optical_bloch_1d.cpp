#include "toxal/physics/optical_bloch_1d.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool v,const char*m){if(!v)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  for(double n:{1.0,1.45,2.7})for(double fraction:{.125,.25,.375,.5,.75,1.}){
   std::array<BlochLayer1D,1> layers{{{n,fraction*w/n}}};
   auto b=solve_optical_bloch_1d(w,layers);
   const double D=std::cos(2*pi*fraction);
   require(b.half_trace&&std::abs(*b.half_trace-D)<2e-12,"homogeneous discriminant");
   require(b.phase_rad&&std::abs(*b.phase_rad-std::acos(D))<1e-6,"homogeneous folded phase");
   require(b.attenuation_per_period&&*b.attenuation_per_period==0,"homogeneous no attenuation");
   const bool edge=fraction==.5||fraction==1.;
   require(b.band==(edge?BlochBand1D::edge_neighborhood:BlochBand1D::propagating),"homogeneous class");
  }
  for(auto [h,l]:std::array<std::pair<double,double>,3>{{{2.,1.5},{3.,1.},{1000.,.1}}}){
   std::array<BlochLayer1D,2> q{{{h,w/(4*h)},{l,w/(4*l)}}};
   auto b=solve_optical_bloch_1d(w,q);
   require(b.band==BlochBand1D::stop_band,"quarter-wave gap");
   require(b.phase_rad&&std::abs(*b.phase_rad-pi)<1e-12,"negative trace phase pi");
   require(b.attenuation_per_period&&std::abs(*b.attenuation_per_period-std::log(h/l))<2e-12,"quarter-wave gap attenuation");
   std::swap(q[0],q[1]);
   auto reversed=solve_optical_bloch_1d(w,q);
   require(std::abs(*b.half_trace-*reversed.half_trace)<1e-10,"cyclic order invariance");
  }
  // Log-scaled supercell discriminant outside representable double range.
  std::vector<BlochLayer1D> many;
  for(int i=0;i<1024;++i){many.push_back({4.,w/16});many.push_back({1.,w/4});}
  auto huge=solve_optical_bloch_1d(w,many);
  require(huge.band==BlochBand1D::stop_band&&!huge.half_trace,"large trace representation");
  require(huge.attenuation_per_period&&std::abs(*huge.attenuation_per_period-1024*std::log(4.))<1e-9,"large gap stable logarithm");
  // Near cancellation of large inverse-order blocks cannot be certified
  // from floating-point traces; the diagnostic must not invent a band.
  std::vector<BlochLayer1D> cancel;
  for(int i=0;i<8;++i){cancel.push_back({1000.,w/4000});cancel.push_back({1.,w/4});}
  for(int i=0;i<8;++i){cancel.push_back({1.,w/4});cancel.push_back({1000.,w/4000});}
  auto unsure=solve_optical_bloch_1d(w,cancel);
  require(unsure.band==BlochBand1D::unresolved&&!unsure.phase_rad&&!unsure.attenuation_per_period,
          "ill-conditioned trace must not invent a band");
  // A positive period is required; zero width does not add an interface.
  std::array<BlochLayer1D,2> withzero{{{7.,0.},{1.5,w/3}}};
  auto b=solve_optical_bloch_1d(w,withzero);
  require(b.band==BlochBand1D::edge_neighborhood,"zero width ignored");
  bool rejected=false;
  try { std::array<BlochLayer1D,1> bad{{{1.5,0}}};(void)solve_optical_bloch_1d(w,bad);}
  catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"zero period rejected");
  rejected=false;
  try { std::array<BlochLayer1D,1> bad{{{0.,w}}};(void)solve_optical_bloch_1d(w,bad);}
  catch(const std::invalid_argument&){rejected=true;}
  require(rejected,"invalid index rejected");
  for(double bad_wave:{-1.,0.,std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}){
   rejected=false;
   try {(void)solve_optical_bloch_1d(bad_wave,withzero);}
   catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"invalid wavelength rejected");
  }
  for(double bad_tol:{0.,.1,std::numeric_limits<double>::infinity()}){
   rejected=false;
   try {(void)solve_optical_bloch_1d(w,withzero,bad_tol);}
   catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"invalid edge tolerance rejected");
  }
  for(double bad_d:{-1.,std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::quiet_NaN()}){
   rejected=false;
   try {std::array<BlochLayer1D,1> bad{{{1.5,bad_d}}};(void)solve_optical_bloch_1d(w,bad);}
   catch(const std::invalid_argument&){rejected=true;}
   require(rejected,"invalid thickness rejected");
  }
  std::cout<<"18 homogeneous, 3 bilayer gaps, extreme trace/cancellation and 13 zero-width/invalid controls passed\n";
  return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
