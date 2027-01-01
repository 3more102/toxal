#include "toxal/physics/optical_coherent_absorption.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,incident,exit,left,right,cross_real,cross_imag,min,max,reciprocity,ledger,subtraction_left\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width,left,right,cross_real,cross_imag\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<Layer>&a){
  auto r=normal_incidence_coherent_absorption(w,ni,ne,a);
  s<<id<<','<<kind<<','<<w<<','<<ni<<','<<ne<<','<<r.total.left<<','<<r.total.right<<','<<r.total.cross.real()<<','<<r.total.cross.imag()<<','<<r.min_absorption<<','<<r.max_absorption<<','<<r.reciprocity_residual<<','<<r.scattering_ledger_residual<<','<<1-r.left_response.reflectance-r.left_response.transmittance<<'\n';
  for(std::size_t j=0;j<a.size();++j){const auto& g=r.layers[j];l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<','<<g.left<<','<<g.right<<','<<g.cross.real()<<','<<g.cross.imag()<<'\n';}
  ++id;
 };
 for(double b:{0.,1e-300,1e-20,1e-6,.1,4.})for(double width:{.001,.25,1.,10000.})for(double ne:{1.,2.1})
  run(0,1,ne,{{Complex{1.3,b},width*w}});
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double width:{.03,.25,3.})run(1,1.2,2.1,{{Complex{n,n*.01},width*w}});
 for(int count:{2,8,32,96})for(double b:{0.,1e-20,.01}){
  std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({Complex{3.6,b},w/(4*3.6)});a.push_back({Complex{1.4,b},w/(4*1.4)});}
  run(2,1,1,a);
 }
 for(double width:{.5,20.,1000.,10000.})for(double b:{.01,.5,4.}){
  run(3,1.2,2.1,{{Complex{1.4,.02},w*.2},{Complex{2.,b},width*w},{Complex{1.5,.1},w*.3}});
  run(4,2.1,1.2,{{Complex{1.5,.1},w*.3},{Complex{2.,b},width*w},{Complex{1.4,.02},w*.2}});
 }
 for(double width:{0.,.1,1.,100.})run(5,1,2,{{Complex{0.,2.},width*w},{Complex{1.4,.03},w*.2},{Complex{1.1,.2},0.}});
 std::cout<<id<<" native coherent absorption cases\n";
}
