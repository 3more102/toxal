#include "toxal/physics/optical_circular_polarization_log.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,family,wavelength,incident,exit,Exr,Exi,Eyr,Eyi,R,logR,Rs1,Rs2,Rs3,Rdefined,T,logT,Ts1,Ts2,Ts3,Tdefined,A,logA,residual\n";
 l<<std::setprecision(17)<<"case,i,epr,epi,emr,emi,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int family,double ni,double ne,const std::vector<CircularDielectricLayer>&a,Complex x,Complex y){
  auto r=normal_circular_polarization_log_stack(w,ni,ne,a,x,y);
  auto p=r.reflection,t=r.transmission;
  s<<id<<','<<family<<','<<w<<','<<ni<<','<<ne<<','<<x.real()<<','<<x.imag()<<','<<y.real()<<','<<y.imag()<<','<<p.power<<','<<p.log_power<<','<<p.s1<<','<<p.s2<<','<<p.s3<<','<<p.polarization_defined<<','<<t.power<<','<<t.log_power<<','<<t.s1<<','<<t.s2<<','<<t.s3<<','<<t.polarization_defined<<','<<r.absorptance<<','<<r.log_absorptance<<','<<r.power_balance_residual<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].epsilon_plus.real()<<','<<a[j].epsilon_plus.imag()<<','<<a[j].epsilon_minus.real()<<','<<a[j].epsilon_minus.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 const std::vector<std::pair<Complex,Complex>> states{{1.,0.},{1.,1.},{1.,Complex{0,1}},{1.,Complex{0,-1}},{Complex{.3,.2},Complex{.7,-.1}}};
 for(auto [x,y]:states){run(0,1,1,{},x,y);run(1,1.2,2.1,{{Complex{2.25,.1},Complex{2.25,.1},w*.4}},x,y);}
 for(double d:{.1,.25,1.,1000.})for(auto [x,y]:states)
  run(2,1,1,{{Complex{2.25,.2},Complex{2.89,.1},w*d}},x,y);
 for(double loss:{1e-20,.01,4.})for(double d:{.25,1000.})for(auto [x,y]:states)
  run(3,1,1,{{Complex{2.,loss},Complex{2.,2*loss},w*d}},x,y);
 for(int count:{2,8,32})for(auto [x,y]:states){
  std::vector<CircularDielectricLayer>a;for(int j=0;j<count;++j){a.push_back({Complex{2.4,.03},Complex{3.1,.02},w*.2});a.push_back({Complex{1.4,.01},Complex{2.1,.04},w*.1});}
  run(4,1.2,2.1,a,x,y);
 }
 std::cout<<id<<" native circular polarization log cases\n";
}
