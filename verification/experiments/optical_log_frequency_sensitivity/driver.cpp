#include "toxal/physics/optical_log_frequency_sensitivity.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,incident,exit,rp_real,rp_imag,Rp,logTp,phasep,nominal_T,fd_logTp,fd_valid\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width,dnreal,dnimag\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<Layer>&a,const std::vector<Complex>&d){
  auto r=normal_log_frequency_sensitivity(w,ni,ne,a,d);
  auto b=normal_incidence_log_stack(w,ni,ne,a);
  const double h=1e-5;
  auto lo=a,hi=a;bool valid=true;
  for(std::size_t j=0;j<a.size();++j){
   lo[j].index-=h*d[j];hi[j].index+=h*d[j];
   if(lo[j].index.real()<0||lo[j].index.imag()<0||hi[j].index.real()<0||hi[j].index.imag()<0||
      lo[j].index==Complex{}||hi[j].index==Complex{}||h*std::abs(d[j])>.01*std::abs(a[j].index))valid=false;
  }
  double fd=0;
  if(valid)fd=(normal_incidence_log_stack(w*std::exp(-h),ni,ne,hi).log_transmittance-
        normal_incidence_log_stack(w*std::exp(h),ni,ne,lo).log_transmittance)/(2*h);
  s<<id<<','<<kind<<','<<w<<','<<ni<<','<<ne<<','<<r.reflection_derivative.real()<<','<<r.reflection_derivative.imag()<<','<<r.reflectance_derivative<<','<<r.log_transmittance_derivative<<','<<r.transmission_phase_derivative<<','<<b.transmittance<<','<<fd<<','<<valid<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<','<<d[j].real()<<','<<d[j].imag()<<'\n';
  ++id;
 };
 for(double width:{0.,.125,.375,1.,100.,1e6})for(Complex d:{Complex{},Complex{.2,.3},Complex{-1.,0.}})run(0,1,1,{{1.,width*w}},{d});
 for(double b:{.01,.5,4.})for(double width:{1.,20.,100.,1000.,10000.})for(Complex d:{Complex{},Complex{.25,.5},Complex{-1.3,-b}})run(1,1.2,2.3,{{Complex{1.3,b},width*w}},{d});
 for(int count:{2,8,32,128})for(double loss:{0.,.03})for(int mode:{0,1,2}){
  std::vector<Layer>a;std::vector<Complex>d;
  for(int j=0;j<count;++j){a.push_back({Complex{3.6,loss},w/(4*3.6)});a.push_back({Complex{1.4,loss},w/(4*1.4)});
   d.push_back(mode==0?Complex{}:mode==1?Complex{.2,.03}:Complex{-3.6,-loss});
   d.push_back(mode==0?Complex{}:mode==1?Complex{-.1,.02}:Complex{-1.4,-loss});}
  run(2,1,1,a,d);
 }
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double width:{0.,.03,.25,3.})for(int mode:{0,1,2}){
  const Complex z{n,n*.01};
  run(3,1.2,2.1,{{z,width*w},{Complex{1.7,.03},w*.4}},{mode==0?Complex{}:mode==1?z*Complex{.3,.1}:Complex{.2,.03},Complex{.05,.01}});
 }
 for(double width:{.5,20.,1000.})for(double b:{.01,.5,4.}){
  run(4,1.2,2.1,{{Complex{1.4,.02},w*.2},{Complex{2.,b},width*w},{Complex{1e-20,1e-22},w*.3}},
   {Complex{.05,.01},Complex{-.2,.03},Complex{1e-21,1e-23}});
 }
 std::cout<<id<<" native joint frequency/material sensitivity cases\n";
}
