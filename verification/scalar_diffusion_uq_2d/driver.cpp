#include "fixture.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace toxal::physics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);int id=0;
 auto run=[&](size_t n,size_t samples,uint64_t seed,bool deterministic=false){
  auto p=fixture::problem();DiffusionUQOptions2D o;o.samples=samples;o.seed=seed;o.coarse_subdivisions=n;o.exceedance_threshold=.035;o.conductivity={.75,1.25};o.source={.5,1.5};
  if(deterministic){o.conductivity={1,1};o.source={1,1};}
  auto start=std::chrono::steady_clock::now();auto r=solve_scalar_diffusion_uq_2d(p,o,fixture::solver());
  auto secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(argc>1){std::cout<<id++<<","<<n<<","<<samples<<","<<secs<<"\n";return;}
  std::cout<<"R,"<<id<<","<<n<<","<<samples<<","<<seed<<","<<deterministic<<","<<r.area_mean_change_rms<<","<<r.maximum_change_rms<<"\n";
  size_t j=0;for(auto& a:r.samples)std::cout<<"P,"<<id<<","<<j++<<","<<a.conductivity_stratum<<","<<a.source_stratum<<","<<a.conductivity_multiplier<<","<<a.source_multiplier<<","<<a.coarse_area_mean<<","<<a.fine_area_mean<<","<<a.coarse_maximum<<","<<a.fine_maximum<<","<<a.coarse_true_residual<<","<<a.fine_true_residual<<"\n";
  auto s=[&](int kind,auto a){std::cout<<"S,"<<id<<","<<kind<<","<<a.mean<<","<<a.sample_standard_deviation<<","<<a.minimum<<","<<a.maximum<<","<<a.p05<<","<<a.p50<<","<<a.p95<<","<<a.fraction_strictly_above_threshold<<"\n";};
  s(0,r.coarse_area_mean);s(1,r.fine_area_mean);s(2,r.coarse_maximum);s(3,r.fine_maximum);s(4,r.paired_mean_change);s(5,r.paired_maximum_change);++id;
 };
 run(4,32,42);run(8,32,42);run(16,32,42);run(4,128,42);run(4,256,7);run(4,8,42,true);run(4,1,0,true);
}
