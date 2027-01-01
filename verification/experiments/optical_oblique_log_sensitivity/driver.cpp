#include "toxal/physics/optical_oblique_log_sensitivity.hpp"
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
 std::ofstream sfile(dir/"summary.csv"),l(dir/"layers.csv");
 sfile<<std::setprecision(17)<<"case,kind,pol,selected,wavelength,incident,exit,s,exit_kind,rp_real,rp_imag,Rp,logTp,logEp,phasep,power_defined,phase_defined,nominal_T,fd_logTp,fd_valid\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9,k=2*std::numbers::pi_v<double>/w;int id=0;
 auto run=[&](int kind,Polarization p,double ni,double ne,double s,const std::vector<Layer>&a,std::size_t selected){
  auto r=oblique_log_thickness_sensitivity(w,ni,ne,s,p,a,selected);
  auto base=oblique_incidence_log_stack(w,ni,ne,s,p,a);
  auto lo=a,hi=a;const double step=1e-5/k;
  if(a[selected].thickness_m>=step)lo[selected].thickness_m-=step;
  hi[selected].thickness_m+=step;
  const double du=k*(hi[selected].thickness_m-lo[selected].thickness_m);
  double fd=0;
  if(r.log_power_defined)fd=(oblique_incidence_log_stack(w,ni,ne,s,p,hi).log_transmittance-oblique_incidence_log_stack(w,ni,ne,s,p,lo).log_transmittance)/du;
  sfile<<id<<','<<kind<<','<<int(p)<<','<<selected<<','<<w<<','<<ni<<','<<ne<<','<<s<<','<<int(r.exit_kind)<<','<<r.reflection_derivative.real()<<','<<r.reflection_derivative.imag()<<','<<r.reflectance_derivative<<','<<r.log_transmittance_derivative<<','<<r.log_tangential_amplitude_derivative<<','<<r.transmission_phase_derivative<<','<<r.log_power_defined<<','<<r.tangential_phase_defined<<','<<base.transmittance<<','<<fd<<','<<r.log_power_defined<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 for(auto p:{Polarization::te,Polarization::tm}){
  for(double s:{0.,.5,std::nextafter(1.,0.),1.,std::nextafter(1.,2.),1.5,std::nextafter(2.,0.)}){
   std::vector<Layer>a{{Complex{1.7,.03},w*.2},{Complex{1.4,.04},0.}};
   for(std::size_t j=0;j<a.size();++j)run(0,p,2,1,s,a,j);
  }
  for(double s:{std::nextafter(1.,0.),1.,std::nextafter(1.,2.),1.5})for(double width:{0.,.1,1.,20.,1000.})
    run(1,p,2,2,s,{{1.,w*width}},0);
  for(double s:{.1,1.,1.9})for(double b:{.01,.5,4.})for(double width:{1.,100.,10000.})
    run(2,p,2,2.5,s,{{Complex{1.4,b},width*w}},0);
  for(int count:{2,8,32,96})for(double s:{.5,1.,1.5}){
   std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({3.4,w/(4*3.4)});a.push_back({1.4,w/(4*1.4)});}
   for(auto j:{std::size_t(0),a.size()/2,a.size()-1})run(3,p,2,2,s,a,j);
  }
  for(double s:{.5,1.,1.5})for(double n:{1e-8,1e-20,1e-30}){
   std::vector<Layer>a{{Complex{n,n*.01},w*.25},{1.,w*.2}};
   for(std::size_t j=0;j<a.size();++j)run(4,p,2,2,s,a,j);
  }
 }
 std::cout<<id<<" native oblique sensitivity sweeps\n";
}
