#include "toxal/physics/optical_repeated_stack_log.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,index,repeats,status,compositions,present,RLreal,RLimag,RRreal,RRimag,logT,phase,T,re_diag,te_diag,expanded_valid,expanded_logT,expanded_Rreal,expanded_Rimag\n";
 l<<std::setprecision(17)<<"case,i,nreal,nimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,double ni,const std::vector<Layer>&a,std::uint64_t n){
  auto r=normal_incidence_repeated_stack_log(w,ni,a,n);LogStackResult L{},R{},ex{};bool expanded=false;
  if(r.left){L=*r.left;R=*r.right;}
  if(n<=64){
   std::vector<Layer>all;for(std::uint64_t j=0;j<n;++j)all.insert(all.end(),a.begin(),a.end());
   try{ex=normal_incidence_log_stack(w,ni,ni,all);expanded=true;}catch(...){}
  }
  s<<id<<','<<kind<<','<<w<<','<<ni<<','<<n<<','<<int(r.status)<<','<<r.compositions<<','<<bool(r.left)<<','<<L.reflection.real()<<','<<L.reflection.imag()<<','<<R.reflection.real()<<','<<R.reflection.imag()<<','<<L.log_transmittance<<','<<L.transmission_phase_rad<<','<<L.transmittance<<','<<r.reflection_roundoff_diagnostic<<','<<r.log_amplitude_phase_roundoff_diagnostic<<','<<expanded<<','<<ex.log_transmittance<<','<<ex.reflection.real()<<','<<ex.reflection.imag()<<'\n';
  for(std::size_t j=0;j<a.size();++j)l<<id<<','<<j<<','<<a[j].index.real()<<','<<a[j].index.imag()<<','<<a[j].thickness_m<<'\n';
  ++id;
 };
 for(auto n:{1ULL,2ULL,8ULL,64ULL,1024ULL,1000000ULL,1000000000ULL,1000000000000ULL}){
  run(0,1,{{1.,w*.125}},n);
  run(1,1,{{Complex{1.3,.2},w*.2}},n);
  run(2,1,{{Complex{1.3,4.},w*.4}},n);
  for(double b:{0.,.01})run(3,1,{{Complex{3.6,b},w/(4*3.6)},{Complex{1.4,b},w/(4*1.4)}},n);
  run(4,1.2,{{1.4,w*.15},{1.8,w*.2}},n);
 }
 for(double n:{10.,1e3,1e6,1e8,1e12})for(auto r:{1ULL,2ULL,4ULL,64ULL})run(5,1,{{n,w/(4*n)}},r);
 for(double n:{1e-4,1e-10,1e-20,1e-30})for(auto r:{1ULL,4ULL,64ULL,1000000ULL})
  run(6,1,{{Complex{n,n*.01},w*.25},{Complex{1.7,.03},w*.4}},r);
 std::cout<<id<<" native repeated stack cases\n";
}
