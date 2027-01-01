#include "toxal/physics/optical_incoherent_transport.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),q(dir/"sections.csv"),l(dir/"layers.csv");
 s<<std::setprecision(17)<<"case,kind,wavelength,RL,TL,AL,logRL,logTL,logAL,RR,TR,AR,logRR,logTR,logAR,ledger,reciprocity\n";
 q<<std::setprecision(17)<<"case,section,kind,left,right,depth\n";
 l<<std::setprecision(17)<<"case,section,layer,nreal,nimag,width\n";
 const double w=650e-9;int id=0;
 auto run=[&](int kind,const std::vector<IncoherentSection>&a){
  auto r=solve_incoherent_optical_transport(w,a);
  const auto&x=r.left;const auto&y=r.right;
  s<<id<<','<<kind<<','<<w<<','<<x.reflectance<<','<<x.transmittance<<','<<x.absorptance<<','<<x.log_reflectance<<','<<x.log_transmittance<<','<<x.log_absorptance<<','<<y.reflectance<<','<<y.transmittance<<','<<y.absorptance<<','<<y.log_reflectance<<','<<y.log_transmittance<<','<<y.log_absorptance<<','<<r.maximum_log_power_balance_residual<<','<<r.log_transmission_reciprocity_residual<<'\n';
  for(std::size_t j=0;j<a.size();++j){
   if(const auto*c=std::get_if<CoherentIntensitySection>(&a[j])){
    q<<id<<','<<j<<",0,"<<c->left_index<<','<<c->right_index<<",0\n";
    for(std::size_t h=0;h<c->layers.size();++h){auto z=c->layers[h];l<<id<<','<<j<<','<<h<<','<<z.index.real()<<','<<z.index.imag()<<','<<z.thickness_m<<'\n';}
   }else{auto b=std::get<IncoherentBulkSection>(a[j]);q<<id<<','<<j<<",1,"<<b.index<<','<<b.index<<','<<b.optical_depth<<'\n';}
  }
  ++id;
 };
 for(double n:{1.,1.5,10.,1e20,1e100,1e150})for(double d:{0.,1e-120,1e-8,.1,10.,10000.})
  run(0,{CoherentIntensitySection{1,n,{}},IncoherentBulkSection{n,d},CoherentIntensitySection{n,1,{}}});
 for(double d:{0.,1e-300,1e-120,.01,1000.})
  run(1,{CoherentIntensitySection{1e-150,1e150,{}},IncoherentBulkSection{1e150,d},CoherentIntensitySection{1e150,1e-150,{}}});
 for(double d:{0.,.01,1.,100.,10000.})for(double b:{0.,1e-20,.05,.5}){
  run(2,{CoherentIntensitySection{1.2,2.1,{{Complex{1.4,b},w*.2},{Complex{2.4,.1},w*.35}}},
      IncoherentBulkSection{2.1,d},CoherentIntensitySection{2.1,1.3,{{Complex{1.6,.02},w*.4}}}});
 }
 for(int n:{1,4,16})for(double d:{0.,.1,10.}){
  std::vector<IncoherentSection>a;
  for(int j=0;j<n;++j){a.push_back(CoherentIntensitySection{1,2,{}});a.push_back(IncoherentBulkSection{2,d});a.push_back(CoherentIntensitySection{2,1,{}});}
  run(3,a);
 }
 for(double n:{1e-20,1e-8,2.})for(double d:{0.,.2,10000.})
  run(4,{CoherentIntensitySection{1,1.5,{{Complex{n,n*.01},w*.25}}},IncoherentBulkSection{1.5,d}});
 std::cout<<id<<" native incoherent transport cases\n";
}
