#include "toxal/physics/optical_bloch_scan_1d.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <vector>
#include <limits>
using namespace toxal::optics;
void emit(std::optional<double> v){if(v)std::cout<<*v;else std::cout<<"NA";}
int main(int argc,char**){
 std::cout<<std::setprecision(17);
 const double w=650e-9;
 int id=0;
 auto run=[&](int kind,double ratio,double lo,double hi,double width,size_t budget,std::vector<BlochLayer1D> l){
  auto start=std::chrono::steady_clock::now();
  BlochScanOptions1D opt{width,1e-12,budget};auto r=scan_optical_bloch_1d(lo,hi,l,opt);
  const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  auto fixed=[&](size_t n){size_t hits=0;for(size_t i=0;i<n;i++){
   double x=lo+(hi-lo)*double(i)/double(n-1);
   auto b=solve_optical_bloch_1d(x,l);
   if(b.band==BlochBand1D::stop_band)hits++;
  }return hits;};
  const size_t coarse=fixed(65),same=fixed(r.evaluation_count);
  if(argc>1){std::cout<<id<<","<<r.evaluation_count<<","<<elapsed<<","<<r.intervals.size()<<"\n";id++;return;}
  std::cout<<"R,"<<id<<","<<kind<<","<<ratio<<","<<lo<<","<<hi<<","<<width<<","<<budget<<","<<r.evaluation_count<<","<<r.intervals.size()<<","<<r.edge_brackets.size()<<","<<r.unresolved_log_width<<","<<coarse<<","<<same;
  for(auto z:l)std::cout<<","<<z.refractive_index<<","<<z.thickness_m;std::cout<<"\n";
  for(auto a:r.intervals){std::cout<<"I,"<<id<<","<<a.lower_wavelength_m<<","<<a.upper_wavelength_m<<","<<static_cast<int>(a.classification)<<","<<static_cast<int>(a.reason)<<",";emit(a.estimated_lower_trace);std::cout<<",";emit(a.estimated_upper_trace);std::cout<<"\n";}
  for(auto a:r.edge_brackets)std::cout<<"B,"<<id<<","<<a.lower_wavelength_m<<","<<a.upper_wavelength_m<<","<<a.target_trace_sign<<","<<a.lower_is_gap<<"\n";
  for(auto a:r.samples){std::cout<<"S,"<<id<<","<<a.wavelength_m<<",";if(a.result){std::cout<<static_cast<int>(a.result->dispersion.band)<<",";emit(a.result->dispersion.half_trace);}else std::cout<<"NA,NA";std::cout<<"\n";}
  id++;
 };
 for(double r:{3.,1.1,1.001,1.0001,1.00001,1.000001})for(double width:{1e-4,1e-6,1e-8})
   run(0,r,.65*w,1.7*w,width,20000,{{r,w/(4*r)},{1.,w/4}});
 // Multiple positive/negative D branches (second and third repeated bands)
 for(double r:{1.2,2.5})for(double width:{1e-5,1e-7})
   run(0,r,.14*w,1.7*w,width,20000,{{r,w/(4*r)},{1.,w/4}});
 for(double width:{1e-4,1e-6,1e-8})
   run(1,1.,.9*w,1.1*w,width,20000,{{1.,w/2}});
 for(size_t budget:{3,7,31,127})
   run(2,1.00001,.65*w,1.7*w,1e-9,budget,{{1.00001,w/(4*1.00001)},{1.,w/4}});
 for(double width:{1e-4,1e-6,1e-8}) {
  run(3,0.,400e-9,1300e-9,width,20000,{{2.1,93e-9},{1.35,152e-9},{3.1,68e-9}});
  run(3,0.,400e-9,1300e-9,width,20000,{{1.2,70e-9},{2.3,110e-9},{1.6,85e-9},{2.8,140e-9},{1.4,112e-9}});
 }
 // Adjacent representable endpoints: cannot split, preserve exact coverage.
 run(4,1.,w,std::nextafter(w,std::numeric_limits<double>::infinity()),1e-12,10,{{1.,w/2}});
}
