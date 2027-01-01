#include "toxal/physics/optical_conductive_sheet_stack.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"elements.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,incident,exit,rreal,rimag,R,logT,phase,T,sumA,residual\n";
 l<<std::setprecision(17)<<"case,i,kind,real,imag,width,A,logA\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,double ne,const std::vector<SheetStackElement>&a){
  auto r=normal_incidence_conductive_sheet_stack(w,ni,ne,a);
  const auto&b=r.response;s<<id<<','<<kind<<','<<w<<','<<ni<<','<<ne<<','<<b.reflection.real()<<','<<b.reflection.imag()<<','<<b.reflectance<<','<<b.log_transmittance<<','<<b.transmission_phase_rad<<','<<b.transmittance<<','<<r.summed_absorption<<','<<r.power_balance_residual<<'\n';
  for(std::size_t j=0;j<a.size();++j){
   auto v=r.absorbed[j];
   if(auto bulk=std::get_if<Layer>(&a[j]))l<<id<<','<<j<<",0,"<<bulk->index.real()<<','<<bulk->index.imag()<<','<<bulk->thickness_m<<','<<v.absorbed_fraction<<','<<v.log_absorbed_fraction<<'\n';
   else{auto g=std::get<ConductiveOpticalSheet>(a[j]).normalized_admittance;l<<id<<','<<j<<",1,"<<g.real()<<','<<g.imag()<<",0,"<<v.absorbed_fraction<<','<<v.log_absorbed_fraction<<'\n';}
  }
  ++id;
 };
 for(double re:{0.,1e-300,1e-20,.1,2.,100.,1e200})for(double im:{0.,.5,-5.})for(double ne:{1.,2.1})
  run(0,1,ne,{ConductiveOpticalSheet{Complex{re,im}}});
 for(double g:{.01,1.,10.})for(double d:{0.,.1,.25,1.})
  run(1,1.2,1.8,{ConductiveOpticalSheet{Complex{g,.3}},Layer{Complex{1.4,.02},w*d},ConductiveOpticalSheet{Complex{g,-.1}}});
 for(double d:{.5,20.,1000.,10000.})for(double b:{.01,.5,4.}){
  run(2,1.2,2.1,{ConductiveOpticalSheet{Complex{.5,.2}},Layer{Complex{1.4,b},w*d},ConductiveOpticalSheet{Complex{2.,-.3}}});
  run(3,2.1,1.2,{ConductiveOpticalSheet{Complex{2.,-.3}},Layer{Complex{1.4,b},w*d},ConductiveOpticalSheet{Complex{.5,.2}}});
 }
 for(int count:{2,8,32,96})for(double g:{.01,.5,2.}){
  std::vector<SheetStackElement>a;for(int j=0;j<count;++j){a.push_back(ConductiveOpticalSheet{Complex{g,.2}});a.push_back(Layer{1.5,w*.15});}
  run(4,1,1,a);
 }
 for(double n:{1e-4,1e-10,1e-20,1e-30})run(5,1,1,{Layer{Complex{n,n*.01},w*.25},ConductiveOpticalSheet{Complex{1.,.1}}});
 std::cout<<id<<" native conductive-sheet stack cases\n";
}
