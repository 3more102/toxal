#include "toxal/physics/optical_oblique_layer_absorption_log.hpp"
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
 sfile<<std::setprecision(17)<<"case,kind,pol,wavelength,incident,exit,s,exit_kind,R,T,sumA,residual,flux_subtraction_A\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width,A,logA\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,Polarization pol,double ni,double ne,double s,const std::vector<Layer>&a){
  auto r=oblique_incidence_layer_absorption_log(w,ni,ne,s,pol,a);
  sfile<<id<<','<<kind<<','<<int(pol)<<','<<w<<','<<ni<<','<<ne<<','<<s<<','<<int(r.response.exit_kind)<<','<<r.response.reflectance<<','<<r.response.transmittance<<','<<r.summed_absorption<<','<<r.power_balance_residual<<','<<1-r.response.reflectance-r.response.transmittance<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<','<<r.layers[j].absorbed_fraction<<','<<r.layers[j].log_absorbed_fraction<<'\n';
  ++id;
 };
 for(auto pol:{Polarization::te,Polarization::tm}){
  for(double s:{0.,.5,std::nextafter(1.,0.),1.,std::nextafter(1.,2.),1.5,std::nextafter(2.,0.)}){
   run(0,pol,2,1,s,{{Complex{1.7,.03},w*.2}});
   run(1,pol,2,1,s,{{1.,w*.3},{Complex{1.,1e-20},w*.4}});
  }
  for(double s:{.5,1.,1.5,1.9})for(double width:{.1,1.,20.,100.,1000.})
   run(2,pol,2,2,s,{{Complex{1.,1e-12},w*width},{Complex{1.4,.1},w*.2}});
  for(double s:{.1,1.,1.9})for(double b:{.01,.5,4.})for(double width:{1.,100.,10000.})
   run(3,pol,2,2.5,s,{{Complex{1.4,b},width*w},{Complex{2.1,.02},w*.3}});
  for(int count:{2,8,32,96})for(double s:{.5,1.,1.5}){
   std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({Complex{3.4,.02},w/(4*3.4)});a.push_back({Complex{1.4,1e-18},w/(4*1.4)});}
   run(4,pol,2,2,s,a);
  }
  for(double s:{0.,.5,1.})for(double n:{1e-8,1e-20,1e-30})
   run(5,pol,2,2,s,{{Complex{n,n*.01},w*.25},{Complex{0.,2.},w*.2},{Complex{1.4,.03},w*.1}});
 }
 std::cout<<id<<" native oblique layer absorption sweeps\n";
}
