#include "toxal/physics/optical_log_sensitivity.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,selected,wavelength,incident,exit,rp_real,rp_imag,Rp,logTp,phasep,nominal_T,fd_logTp,fd_scheme,legacy_fd_available,legacy_fd_logTp\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9,k=2*std::numbers::pi_v<double>/w;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<Layer>&a,std::size_t selected){
  const auto r=normal_log_thickness_sensitivity(w,ni,ne,a,selected);
  const auto nominal=normal_incidence_log_stack(w,ni,ne,a);
  auto lo=a,hi=a;const double step=1e-5/k;
  const bool center=a[selected].thickness_m>=step;
  if(center)lo[selected].thickness_m-=step;
  hi[selected].thickness_m+=step;
  const double du=(hi[selected].thickness_m-lo[selected].thickness_m)*k;
  const double fd=(normal_incidence_log_stack(w,ni,ne,hi).log_transmittance-
       normal_incidence_log_stack(w,ni,ne,lo).log_transmittance)/du;
  const double old_hi=normal_incidence_stack(w,ni,ne,hi).transmittance,old_lo=normal_incidence_stack(w,ni,ne,lo).transmittance;
  const bool old_ok=old_hi>0&&old_lo>0;const double old_fd=old_ok?(std::log(old_hi)-std::log(old_lo))/du:0.;
  s<<id<<','<<kind<<','<<selected<<','<<w<<','<<ni<<','<<ne<<','<<r.reflection_derivative.real()<<','<<r.reflection_derivative.imag()<<','<<r.reflectance_derivative<<','<<r.log_transmittance_derivative<<','<<r.transmission_phase_derivative<<','<<nominal.transmittance<<','<<fd<<','<<(center?1:0)<<','<<old_ok<<','<<old_fd<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 for(double width:{0.,.125,.375,1.,100.,1e6})run(0,1,1,{{1.,width*w}},0);
 for(double alpha:{.01,.5,4.})for(double width:{1.,20.,100.,1000.,10000.})run(1,1.2,2.3,{{Complex{1.3,alpha},width*w}},0);
 for(int count:{2,8,32,128})for(double loss:{0.,.03}){
  std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({Complex{3.6,loss},w/(4*3.6)});a.push_back({Complex{1.4,loss},w/(4*1.4)});}
  for(auto j:{std::size_t(0),a.size()/2,a.size()-1})run(2,1,1,a,j);
 }
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double thickness:{0.,.03,.25,3.}){
  std::vector<Layer>a{{Complex{n,n*.01},thickness*w},{Complex{1.7,.03},w*.4}};
  for(std::size_t j=0;j<a.size();++j)run(3,1.2,2.1,a,j);
 }
 for(double width:{.5,20.,1000.})for(double absorption:{.01,.5,4.}){
  std::vector<Layer>a{{Complex{1.4,.02},w*.2},{Complex{2.,absorption},w*width},{1e-20,w*.3}};
  for(std::size_t j=0;j<a.size();++j)run(4,1.2,2.1,a,j);
 }
 for(int count:{4,16,32}){
  std::vector<Layer>a;for(int j=0;j<count;++j)a.push_back({Complex{1.2+.2*(j%5),.01*(j%3)},w*(.07+.013*j)});
  for(std::size_t j=0;j<a.size();++j)run(5,1.2,1.8,a,j);
 }
 std::cout<<id<<" native thickness sensitivity cases\n";
}
