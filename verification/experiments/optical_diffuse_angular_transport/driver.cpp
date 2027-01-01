#include "toxal/physics/optical_diffuse_angular_transport.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,family,pol,wavelength,incident,exit,tolerance,budget,status,evaluations,panels,rounded,R,T,A,logR,logT,logA,indicator,ledger\n";
 l<<std::setprecision(17)<<"family,i,nreal,nimag,width\n";
 const double w=650e-9;
 struct Family{double ni,ne;std::vector<Layer>a;};
 std::vector<Family> families{{1,1,{}},{2,1,{}},{1,2,{}},{1,1,{{Complex{1.5,1e-20},w*.1}}},
 {1,1,{{Complex{1.3,.2},w*.4}}},{1,1,{{Complex{1.3,4.},1000*w}}},
 {1.2,1.8,{{Complex{1.4,.03},w*.3},{Complex{2.1,.2},w*.2}}},
 {2,1,{{Complex{1.7,.03},w*.2}}},{1,1,{{1.7,w*.4}}}};
 int id=0;
 for(std::size_t k=0;k<families.size();++k){
  auto&f=families[k];
  for(std::size_t j=0;j<f.a.size();++j)l<<k<<','<<j<<','<<f.a[j].index.real()<<','<<f.a[j].index.imag()<<','<<f.a[j].thickness_m<<'\n';
  for(auto p:{Polarization::te,Polarization::tm})for(int mode:{0,1}){
   DiffuseAngularOptions o;o.relative_tolerance=mode==0?1e-7:1e-12;o.maximum_evaluations=mode==0?20000:48;
   auto r=integrate_diffuse_optical_angular_transport(w,f.ni,f.ne,p,f.a,o);
   s<<id++<<','<<k<<','<<int(p)<<','<<w<<','<<f.ni<<','<<f.ne<<','<<o.relative_tolerance<<','<<o.maximum_evaluations<<','<<int(r.status)<<','<<r.evaluations<<','<<r.panels<<','<<r.rounded_grazing_nodes<<','<<r.reflectance<<','<<r.transmittance<<','<<r.absorptance<<','<<r.log_reflectance<<','<<r.log_transmittance<<','<<r.log_absorptance<<','<<r.max_relative_error_indicator<<','<<r.log_power_balance_residual<<'\n';
  }
 }
 std::cout<<id<<" native diffuse angular integrations\n";
}
