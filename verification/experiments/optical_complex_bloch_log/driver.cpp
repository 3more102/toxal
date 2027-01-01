#include "toxal/physics/optical_complex_bloch_log.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,period,status,trace_present,trace_real,trace_imag,logD,argD,logerr,branch_present,atten,phase\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,const std::vector<Layer>&a){
  auto r=solve_optical_complex_bloch_log(w,a);
  s<<id<<','<<kind<<','<<w<<','<<r.period_m<<','<<int(r.status)<<','<<bool(r.half_trace)<<','<<(r.half_trace?r.half_trace->real():0)<<','<<(r.half_trace?r.half_trace->imag():0)<<','<<r.log_abs_half_trace<<','<<r.half_trace_phase_rad<<','<<r.log_trace_roundoff_diagnostic<<','<<bool(r.attenuation_per_period)<<','<<r.attenuation_per_period.value_or(0)<<','<<r.multiplier_phase_rad.value_or(0)<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 for(double b:{0.,1e-20,1e-8,.01,.5,4.})for(double d:{.125,.25,.5,1.,10000.})run(0,{{Complex{1.3,b},w*d}});
 for(double a:{0.,1e-30,1e-15,1e-4})for(double d:{.125,.5,1.,100.})run(1,{{Complex{a,2.},w*d}});
 for(int count:{2,8,32,128})for(double loss:{0.,1e-20,.01,.1})for(double high:{3.6,10.}){
  std::vector<Layer>a;for(int j=0;j<count;++j){a.push_back({Complex{high,loss},w/(4*high)});a.push_back({Complex{1.4,loss},w/(4*1.4)});}
  run(2,a);
 }
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(double d:{.03,.25,3.})for(double b:{0.,.01})
  run(3,{{Complex{n,n*b},w*d},{Complex{1.7,.03},w*.4}});
 for(double d:{.25,.5,1.})for(double q:{0.,1e-15,-1e-15,1e-8,-1e-8})
  run(4,{{1.,w*d*(1+q)}});
 for(double d:{1.,100.,10000.})for(double b:{.01,.5,4.})
  run(5,{{Complex{1.4,.02},w*.2},{Complex{2.,b},w*d},{Complex{1.5,.1},w*.3}});
 std::cout<<id<<" native complex Bloch cases\n";
}
