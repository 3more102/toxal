#include "toxal/physics/optical_bloch_1d.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <numbers>
#include <chrono>
#include <vector>
#include <optional>
using namespace toxal::optics;
void emit(std::optional<double> v){if(v)std::cout<<*v;else std::cout<<"NA";}
int main(int argc,char**argv){
 std::cout<<std::setprecision(17);
 const double w0=650e-9;
 auto cell=[&](int kind){
  std::vector<BlochLayer1D> l;
  if(kind==0)l={{1.83,137e-9}};
  if(kind==1)l={{3.4,w0/(4*3.4)},{1.45,w0/(4*1.45)}};
  if(kind==2)l={{2.1,93e-9},{1.35,152e-9},{3.1,68e-9}};
  if(kind==3)for(int i=0;i<7;i++)l.push_back({1.2+.25*(i%4),65e-9+13e-9*i});
  if(kind==4)for(int i=0;i<31;i++)l.push_back({1.15+.37*(i%5),50e-9+4e-9*(i%11)});
  if(kind==5){for(int i=0;i<8;i++){l.push_back({1000.,w0/4000});l.push_back({1.,w0/4});}for(int i=0;i<8;i++){l.push_back({1.,w0/4});l.push_back({1000.,w0/4000});}}
  if(kind==6)for(int i=0;i<256;i++){l.push_back({4.,w0/16});l.push_back({1.,w0/4});}
  return l;
 };
 if(argc>1){
  for(int kind:{0,1,2,3,4,6}){auto l=cell(kind);size_t n=kind==6?1000:20000;double sum=0;
   auto t=std::chrono::steady_clock::now();for(size_t i=0;i<n;i++){auto a=solve_optical_bloch_1d(w0*(.9+.2*(i%101)/100.),l);sum+=a.log_abs_half_trace;}
   double t0=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
   t=std::chrono::steady_clock::now();for(size_t i=0;i<n;i++){auto a=solve_optical_bloch_slope_1d(w0*(.9+.2*(i%101)/100.),l);sum+=a.dispersion.log_abs_half_trace;}
   std::cout<<kind<<","<<l.size()<<","<<n<<","<<1e6*t0/n<<","<<1e6*std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()/n<<","<<sum<<"\n";
  }return 0;
 }
 auto run=[&](int kind,double w,int family){
  auto l=cell(kind);auto s=solve_optical_bloch_slope_1d(w,l);auto a=solve_optical_bloch_1d(w,l);
  if(a.band!=s.dispersion.band||a.half_trace!=s.dispersion.half_trace||a.phase_rad!=s.dispersion.phase_rad||a.attenuation_per_period!=s.dispersion.attenuation_per_period||a.log_trace_roundoff_estimate!=s.dispersion.log_trace_roundoff_estimate)throw std::runtime_error("dispersion regression");
  std::cout<<kind<<","<<family<<","<<w<<","<<static_cast<int>(a.band)<<",";emit(a.half_trace);std::cout<<",";emit(s.d_half_trace_d_log_wavelength);std::cout<<",";emit(s.d_folded_phase_d_log_wavelength);std::cout<<",";emit(s.folded_group_index);std::cout<<","<<a.log_trace_roundoff_estimate<<","<<s.log_derivative_roundoff_estimate<<","<<a.period_m;
  for(auto z:l)std::cout<<","<<z.refractive_index<<","<<z.thickness_m;std::cout<<"\n";
 };
 for(int k=0;k<5;k++)for(int i=0;i<121;i++)run(k,(420.+8*i)*1e-9,0);
 // Exact analytic Bragg-edge locations for equal optical thickness, and
 // folded homogeneous crossings: symmetric relative perturbations.
 const double q=(3.4/1.45+1.45/3.4)/2;
 double edge=std::asin(std::sqrt(2/(1+q)));
 for(double root:{std::numbers::pi*w0/(2*edge),std::numbers::pi*w0/(2*(std::numbers::pi-edge))})
  for(double h:{-1e-3,-1e-6,-1e-9,-1e-12,-1e-14,0.,1e-14,1e-12,1e-9,1e-6,1e-3})run(1,root*(1+h),1);
 for(int order:{1,2,3})for(double h:{-1e-3,-1e-6,-1e-9,-1e-12,0.,1e-12,1e-9,1e-6,1e-3})run(0,2*1.83*137e-9/order*(1+h),2);
 for(int k:{5,6})for(double h:{-1e-3,-1e-6,0.,1e-6,1e-3})run(k,w0*(1+h),3);
}
