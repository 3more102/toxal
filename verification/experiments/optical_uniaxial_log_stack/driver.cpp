#include "toxal/physics/optical_uniaxial_log_stack.hpp"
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
 sfile<<std::setprecision(17)<<"case,kind,pol,wavelength,incident,exit,s,exit_kind,Rreal,Rimag,R,logT,T,logE,phase,defined,iso_valid,iso_logT\n";
 l<<std::setprecision(17)<<"case,i,etreal,etimag,ezreal,ezimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,Polarization p,double ni,double ne,double s,const std::vector<UniaxialDielectricLayer>&a){
  auto r=uniaxial_dielectric_log_stack(w,ni,ne,s,p,a);
  bool iso=true;std::vector<Layer>b;for(auto q:a){if(q.epsilon_t!=q.epsilon_z)iso=false;b.push_back({std::sqrt(q.epsilon_t),q.thickness_m});}
  double iT=0;if(iso)iT=oblique_incidence_log_stack(w,ni,ne,s,p,b).log_transmittance;
  sfile<<id<<','<<kind<<','<<int(p)<<','<<w<<','<<ni<<','<<ne<<','<<s<<','<<int(r.exit_kind)<<','<<r.reflection.real()<<','<<r.reflection.imag()<<','<<r.reflectance<<','<<r.log_transmittance<<','<<r.transmittance<<','<<r.log_tangential_amplitude<<','<<r.transmission_phase_rad<<','<<r.phase_defined<<','<<iso<<','<<iT<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].epsilon_t.real()<<','<<a[j].epsilon_t.imag()<<','<<a[j].epsilon_z.real()<<','<<a[j].epsilon_z.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 for(auto p:{Polarization::te,Polarization::tm}){
  for(double s:{0.,.5,1.,1.5,std::nextafter(2.,0.)})for(Complex e:{Complex{1.96,.084},Complex{4.,0.}})run(0,p,2,2,s,{{e,e,w*.3}});
  for(double s:{.5,1.,1.5})for(double ez:{.25,1.,4.,16.})for(double loss:{0.,.05})
   run(1,p,2,2,s,{{Complex{2.5,.02},Complex{ez,loss},w*.4}});
  for(double s:{std::nextafter(1.,0.),1.,std::nextafter(1.,2.),1.5})
   run(2,p,2,1,s,{{4.,1.,w*.25},{Complex{1.5,.02},Complex{.75,.03},w*.4}});
  for(double width:{.1,1.,100.,10000.})for(double b:{.001,.1,.5})
   run(3,p,2,2,1.5,{{Complex{2.,b},Complex{.5,.001},width*w}});
  for(double ez:{1e-4,1e-8,1e-12,1e-20})for(double s:{0.,.5,1.})
   run(4,p,2,2,s,{{Complex{2.,.001},Complex{ez,ez*.01},w*.01}});
  for(int count:{2,8,32,96})for(double s:{.5,1.5}){
   std::vector<UniaxialDielectricLayer>a;
   for(int j=0;j<count;++j){a.push_back({Complex{6.,.01},Complex{.8,.002},w*.08});a.push_back({Complex{1.5,.01},Complex{3.,.01},w*.15});}
   run(5,p,2,2,s,a);
  }
 }
 std::cout<<id<<" native uniaxial log stack cases\n";
}
