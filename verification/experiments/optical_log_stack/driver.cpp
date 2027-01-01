#include "toxal/physics/optical_log_stack.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,incident,exit,rreal,rimag,R,logT,phase,T,baseline_status,baseline_T\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<Layer>&a){
  auto r=normal_incidence_log_stack(w,ni,ne,a);
  double old=0;int status=0;try{old=normal_incidence_stack(w,ni,ne,a).transmittance;}catch(...){status=1;}
  s<<id<<','<<kind<<','<<w<<','<<ni<<','<<ne<<','<<r.reflection.real()<<','<<r.reflection.imag()<<','<<r.reflectance<<','<<r.log_transmittance<<','<<r.transmission_phase_rad<<','<<r.transmittance<<','<<status<<','<<old<<'\n';
  for(std::size_t i=0;i<a.size();++i)l<<id<<','<<i<<','<<a[i].index.real()<<','<<a[i].index.imag()<<','<<a[i].thickness_m<<'\n';
  ++id;
 };
 for(double width:{0.,.125,.375,1.,100.,1e6})run(0,1,1,{{1.,width*w}});
 for(double alpha:{.01,.5,4.})for(double width:{1.,20.,100.,1000.,10000.})for(double ne:{1.,2.3})
  run(1,1.,ne,{{Complex{1.3,alpha},width*w}});
 for(int periods:{2,8,32,128})for(double loss:{0.,.001,.1})for(double high:{3.6,10.}){
  std::vector<Layer>a;for(int j=0;j<periods;++j){a.push_back({Complex{high,loss},w/(4*high)});a.push_back({Complex{1.4,loss},w/(4*1.4)});}
  run(2,1,1,a);
 }
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double thickness:{.03,.25,1.,3.})for(double alpha:{0.,.001}){
  run(3,1.2,2.1,{{Complex{n,n*alpha},thickness*w},{Complex{1.7,.03},.4*w}});
 }
 for(int periods:{1,4,16,64})for(double high:{10.,100.,1000.}){
  std::vector<Layer>a;for(int j=0;j<periods;++j){a.push_back({high,w/(4*high)});a.push_back({1/high,w*high/4});}
  run(4,1,1,a);
 }
 for(double width:{.5,20.,1000.})for(double absorption:{.01,.5,4.}){
  std::vector<Layer>a{{Complex{1.4,.02},w*.2},{Complex{2.,absorption},w*width},{1e-20,w*.3}};
  run(5,1.2,2.1,a);std::reverse(a.begin(),a.end());run(6,2.1,1.2,a);
 }
 std::cout<<id<<" native optical log sweeps\n";
}
