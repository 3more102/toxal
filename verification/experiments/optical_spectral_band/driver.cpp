#include "toxal/physics/optical_spectral_band.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 1;
 std::filesystem::create_directories(argv[1]);const std::filesystem::path p(argv[1]);
 std::ofstream summary(p/"summary.csv"),layers(p/"layers.csv"),knots(p/"knots.csv"),channels(p/"channels.csv");
 for(auto* f:{&summary,&layers,&knots,&channels})*f<<std::setprecision(17);
 summary<<"case,incident,exit,status,budget,evals,initial,final,indicator,ledger,logmass\n";
 layers<<"case,nreal,nimag,width\n";knots<<"case,k,rho\n";channels<<"case,channel,fraction,log_fraction,mean_k\n";
 for(int c=0;c<36;++c){
  const int family=c/3, variant=c%3;double ni=1,ne=1.3;
  std::vector<Layer> l;std::vector<SpectralKnot> s{{1e6,.2},{1.4e6,1},{2e6,.1}};
  switch(family){
  case 0:ne=1;break;
  case 1:break;
  case 2:l={{{1.5,0},2e-7}};break;
  case 3:l={{{2,.08},3e-7},{{1.4,.1},1e-7}};break;
  case 4:l={{{2,1e-12},1e-7},{{1.8,0},2e-7}};break;
  case 5:for(int j=0;j<8;++j)l.push_back({{j%2?1.4:2.6,0},2e-7});break;
  case 6:l={{{1,1},.001},{{1.2,.01},2e-7}};s={{1e6,.2},{1.0002e6,1},{1.001e6,.1}};break;
  case 7:l={{{1.4,.1},1e-7},{{1.6,.2},2e-7},{{1.5,0},0}};s={{1e6,0},{1.1e6,0},{1.2e6,1},{1.5e6,0},{2e6,.2}};break;
  case 8:l={{{.04,.6},5e-7},{{2,.01},1e-7}};break;
  case 9:l={{{3.1,0},5e-7},{{1.1,0},4e-7},{{3.1,0},5e-7}};break;
  case 10:l={{{2,1e-7},5e-7}};for(auto& k:s)k.density*=1e200;break;
  case 11:l={{{2,1e-7},5e-7}};for(auto& k:s)k.density*=1e-200;break;
  }
  SpectralBandOptions o; o.relative_tolerance=variant==0?1e-6:1e-10; o.maximum_initial_phase_span_rad=variant==2?3:1;
  if(variant==2)o.maximum_depth=0;
  auto r=integrate_optical_spectral_band(ni,ne,l,s,o);
  summary<<c<<','<<ni<<','<<ne<<','<<static_cast<int>(r.status)<<','<<o.maximum_evaluations<<','<<r.evaluations<<','<<r.initial_panels<<','<<r.final_panels<<','<<r.max_relative_error_indicator<<','<<r.power_balance_residual<<','<<r.log_source_mass<<'\n';
  for(auto a:l)layers<<c<<','<<a.index.real()<<','<<a.index.imag()<<','<<a.thickness_m<<'\n';
  for(auto k:s)knots<<c<<','<<k.inverse_wavelength<<','<<k.density<<'\n';
  auto emit=[&](std::size_t j,auto v){channels<<c<<','<<j<<','<<v.fraction<<','<<v.log_fraction<<','<<v.conditional_mean_inverse_wavelength<<'\n';};
  emit(0,r.reflection);emit(1,r.transmission);for(std::size_t j=0;j<r.absorption.size();++j)emit(j+2,r.absorption[j]);
 }
}
