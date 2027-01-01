#include "toxal/physics/optical_oblique_log_stack.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream sfile(dir/"summary.csv"),l(dir/"layers.csv");
 sfile<<std::setprecision(17)<<"case,kind,pol,wavelength,incident,exit,s,rreal,rimag,R,logT,T,logE,phase,defined,exit_kind,baseline_status,baseline_T\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,Polarization pol,double ni,double ne,double s,const std::vector<Layer>&a){
  auto r=oblique_incidence_log_stack(w,ni,ne,s,pol,a);
  // Diagnostic rounded-angle legacy comparison; exact-critical neighbors
  // are separately reference checked, not used to label legacy regressions.
  double old=0;int status=0;try{old=oblique_incidence_stack(w,ni,ne,std::asin(s/ni),pol,a).transmittance;}catch(...){status=1;}
  sfile<<id<<','<<kind<<','<<int(pol)<<','<<w<<','<<ni<<','<<ne<<','<<s<<','<<r.reflection.real()<<','<<r.reflection.imag()<<','<<r.reflectance<<','<<r.log_transmittance<<','<<r.transmittance<<','<<r.log_tangential_amplitude<<','<<r.transmission_phase_rad<<','<<r.phase_defined<<','<<int(r.exit_kind)<<','<<status<<','<<old<<'\n';
  for(std::size_t i=0;i<a.size();++i)l<<id<<','<<i<<','<<a[i].index.real()<<','<<a[i].index.imag()<<','<<a[i].thickness_m<<'\n';
  ++id;
 };
 for(auto pol:{Polarization::te,Polarization::tm}){
  for(double s:{0.,.5,std::nextafter(1.,0.),1.,std::nextafter(1.,2.),1.5,std::nextafter(2.,0.)}){
   run(0,pol,2,1,s,{});
   run(1,pol,2,1,s,{{Complex{1.7,.03},w*.2}});
  }
  for(double s:{.5,1.,1.5,1.9})for(double width:{.1,1.,20.,100.,1000.})
    run(2,pol,2,2,s,{{1.,w*width}});
  for(double s:{.1,1.,1.9})for(double alpha:{.01,.5,4.})for(double width:{1.,100.,10000.})
    run(3,pol,2,2.5,s,{{Complex{1.4,alpha},width*w}});
  for(int count:{1,8,32,96})for(double s:{.5,1.0,1.5}){
   std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({3.4,w/(4*3.4)});a.push_back({1.4,w/(4*1.4)});}
   run(4,pol,2,2,s,a);
  }
  for(double s:{std::nextafter(1.,0.),1.,std::nextafter(1.,2.)})for(double n:{1e-12,1e-6}){
   run(5,pol,2,2,s,{{Complex{n,0.},w*.25},{1.,w*.2}});
  }
 }
 std::cout<<id<<" native oblique logarithmic sweeps\n";
}
