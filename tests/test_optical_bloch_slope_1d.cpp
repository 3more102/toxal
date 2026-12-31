#include "toxal/physics/optical_bloch_1d.hpp"
#include <cmath>
#include <array>
#include <stdexcept>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;
void req(bool v,const char*m){if(!v)throw std::runtime_error(m);}
int main(){try{
 const double w=650e-9,pi=std::numbers::pi;
 int cases=0;
 for(double n:{1.,1.5,3.})for(double f:{.125,.25,.375,.625,.75,.875,1.125}){
  std::array<BlochLayer1D,1> layers{{{n,f*w/n}}};
  auto a=solve_optical_bloch_slope_1d(w,layers);
  req(a.d_half_trace_d_log_wavelength&&a.folded_group_index&&a.d_folded_phase_d_log_wavelength,"resolved homogeneous slope");
  double d=2*pi*f*std::sin(2*pi*f);
  req(std::abs(*a.d_half_trace_d_log_wavelength-d)<1e-12,"trace derivative");
  req(std::abs(*a.folded_group_index-std::copysign(n,d))<1e-12,"folded group index");
  auto old=solve_optical_bloch_1d(w,layers);
  req(old.half_trace==a.dispersion.half_trace&&old.phase_rad==a.dispersion.phase_rad,"base dispersion preserved");
  cases++;
 }
 for(double f:{.5,1.,1.5}){std::array<BlochLayer1D,1> l{{{2.,f*w/2}}};auto a=solve_optical_bloch_slope_1d(w,l);req(!a.folded_group_index&&!a.d_folded_phase_d_log_wavelength,"degenerate folded phase");cases++;}
 std::array<BlochLayer1D,2> gap{{{3.,w/12},{1.,w/4}}};auto a=solve_optical_bloch_slope_1d(w,gap);req(a.dispersion.band==BlochBand1D::stop_band&&!a.folded_group_index,"gap slope withheld");cases++;
 for(double bad:{0.,-1.}){bool reject=false;try{(void)solve_optical_bloch_slope_1d(bad,gap);}catch(const std::invalid_argument&){reject=true;}req(reject,"invalid wavelength");cases++;}
 std::cout<<cases<<" native sensitivity cases passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
