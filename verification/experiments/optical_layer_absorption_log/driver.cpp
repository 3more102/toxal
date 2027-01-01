#include "toxal/physics/optical_layer_absorption_log.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,incident,exit,R,T,sumA,residual,flux_subtraction_A\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width,A,logA\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<Layer>&a){
  auto r=normal_incidence_layer_absorption_log(w,ni,ne,a);
  s<<id<<','<<kind<<','<<w<<','<<ni<<','<<ne<<','<<r.response.reflectance<<','<<r.response.transmittance<<','<<r.summed_absorption<<','<<r.power_balance_residual<<','<<1-r.response.reflectance-r.response.transmittance<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<','<<r.layers[j].absorbed_fraction<<','<<r.layers[j].log_absorbed_fraction<<'\n';
  ++id;
 };
 for(double b:{0.,1e-300,1e-30,1e-15,1e-6,.1,4.})for(double width:{.001,.25,1.,10000.})run(0,1.2,2.1,{{Complex{1.3,b},width*w}});
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double width:{.03,.25,3.})run(1,1.2,2.1,{{Complex{n,n*.01},width*w}});
 for(int count:{2,8,32,128})for(double b:{0.,1e-20,.01,.1}){
  std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({Complex{3.6,b},w/(4*3.6)});a.push_back({Complex{1.4,b},w/(4*1.4)});}
  run(2,1,1,a);
 }
 for(double width:{.5,20.,1000.,10000.})for(double b:{.01,.5,4.}){
  run(3,1.2,2.1,{{Complex{1.4,.02},w*.2},{Complex{2.,b},width*w},{Complex{1.5,.1},w*.3}});
  run(4,1.2,2.1,{{Complex{1.5,.1},w*.3},{Complex{2.,b},width*w},{Complex{1.4,.02},w*.2}});
 }
 for(double width:{0.,.1,1.,100.})run(5,1,2,{{Complex{0.,2.},width*w},{Complex{1.4,.03},w*.2},{Complex{1.1,.2},0.}});
 std::cout<<id<<" native layer-absorption sweeps\n";
}
