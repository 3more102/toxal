#include "toxal/physics/optical_rotated_birefringent_log.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,family,wavelength,incident,exit,Exr,Exi,Eyr,Eyi,status,cond,diag,R,logR,Rs1,Rs2,Rs3,Rdefined,T,logT,Ts1,Ts2,Ts3,Tdefined,unaccounted\n";
 l<<std::setprecision(17)<<"case,i,e1r,e1i,e2r,e2i,angle,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int family,double ni,double ne,const std::vector<RotatedDielectricLayer>&a,Complex x,Complex y){
  auto r=normal_rotated_birefringent_log_stack(w,ni,ne,a,x,y);
  auto p=r.reflection.value_or(PolarizedLogPower{}),t=r.transmission.value_or(PolarizedLogPower{});
  s<<id<<','<<family<<','<<w<<','<<ni<<','<<ne<<','<<x.real()<<','<<x.imag()<<','<<y.real()<<','<<y.imag()<<','<<int(r.status)<<','<<r.entrance_condition_diagnostic<<','<<r.roundoff_diagnostic<<','<<p.power<<','<<p.log_power<<','<<p.s1<<','<<p.s2<<','<<p.s3<<','<<p.polarization_defined<<','<<t.power<<','<<t.log_power<<','<<t.s1<<','<<t.s2<<','<<t.s3<<','<<t.polarization_defined<<','<<r.unaccounted_power<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].epsilon_1.real()<<','<<a[j].epsilon_1.imag()<<','<<a[j].epsilon_2.real()<<','<<a[j].epsilon_2.imag()<<','<<a[j].axis_angle_rad<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 std::vector<std::pair<Complex,Complex>> in{{1.,0.},{1.,1.},{1.,Complex{0,1}},{Complex{.3,.2},Complex{.7,-.1}}};
 for(auto [x,y]:in){run(0,1,1,{},x,y);run(1,1.2,2.1,{{Complex{2.25,.1},Complex{2.25,.1},.7,w*.4}},x,y);}
 for(double angle:{0.,.2,.7,std::numbers::pi/2})for(auto [x,y]:in)
  run(2,1,1,{{Complex{2.25,.2},Complex{4.,.1},angle,w*.4}},x,y);
 for(double d:{1.,10.,100.,1000.})for(double angle:{0.,.01,.3})for(auto [x,y]:in)
  run(3,1,1,{{Complex{2.,4.},Complex{2.,8.},angle,w*d}},x,y);
 for(int count:{2,8,16})for(double b:{0.,.05})for(auto [x,y]:in){
  std::vector<RotatedDielectricLayer>a;for(int j=0;j<count;++j){a.push_back({Complex{2.2,b},Complex{3.1,b},.2,w*.15});a.push_back({Complex{1.4,b},Complex{2.7,b},-.4,w*.2});}
  run(4,1.2,1.8,a,x,y);
 }
 std::cout<<id<<" native rotated birefringent stack cases\n";
}
