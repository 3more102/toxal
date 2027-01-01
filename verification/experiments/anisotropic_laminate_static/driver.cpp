#include "toxal/physics/anisotropic_laminate_static.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::physics;
int main(int argc,char**argv){
 if(argc!=2)return 1;
 std::filesystem::create_directories(argv[1]);const std::filesystem::path p(argv[1]);
 std::ofstream summary(p/"summary.csv"),phases(p/"phases.csv"),local(p/"local.csv");
 for(auto* f:{&summary,&phases,&local})*f<<std::setprecision(17);
 summary<<"case,normal,g0,g1,g2,status,k00,k11,k22,k01,k02,k12,f0,f1,f2,ag0,ag1,ag2,af0,af1,af2,ee,ae,gr,fr,er\n";
 phases<<"case,phase,weight,k00,k11,k22,k01,k02,k12\n";
 local<<"case,phase,g0,g1,g2,f0,f1,f2,e\n";
 for(int c=0;c<120;++c){
  const int family=c/12,variation=c%12;const unsigned n=static_cast<unsigned>(variation%3);
  const double q=1.+(variation/3)*.25;
  StaticLaminateVector g{q,-.5,.75};
  std::vector<StaticLaminatePhase> v;
  switch(family){
  case 0:v={{{2,2,2,0,0,0},1},{{8,8,8,0,0,0},q}};break;
  case 1:v={{{4,5,6,1,1,.5},1},{{3,7,8,-.5,1,1.5},q},{{8,9,10,2,-1,1},2}};break;
  case 2:v={{{4,5,6,1,1,.5},1e-200},{{3,7,8,-.5,1,1.5},q*1e-200}};break;
  case 3:v={{{4,5,6,1,1,.5},1e200},{{3,7,8,-.5,1,1.5},q*1e200}};break;
  case 4:{
   const double lo=variation<6?1e-100:1e-200,hi=variation<6?1e100:1e200;
   v={{{lo,lo,lo,0,0,0},1},{{hi,hi,hi,0,0,0},q}};g={1,1,1};break;
  }
  case 5:v={{{4,5,6,1,1,.5},1},{{3,7,8,-.5,1,1.5},0},{{8,9,10,2,-1,1},q}};break;
  case 6:v={{{4,5,6,1,1,.5},1},{{3,7,8,-.5,1,1.5},q}};g={0,0,0};break;
  case 7:for(int j=0;j<8;++j){
   const double b=(j+1)*.125,cross=(j%2?-.25:.5);
   v.push_back({{2+b*b,3+cross*cross,4+b*b+cross*cross,b,cross,b*cross},q+j*.125});
  }break;
  case 8:v={{{1,1,1,1,0,0},q}};break;
  case 9:v={{{1,1,1,2,0,0},q}};break;
  }
  for(std::size_t j=0;j<v.size();++j){phases<<c<<','<<j<<','<<v[j].thickness_weight;for(auto x:v[j].tensor)phases<<','<<x;phases<<'\n';}
  summary<<c<<','<<n;for(auto x:g)summary<<','<<x;
  try{
   auto r=homogenize_anisotropic_static_laminate(v,n,g);
   summary<<",ok";for(auto x:r.effective_tensor)summary<<','<<x;for(auto x:r.effective_flux)summary<<','<<x;
   for(auto x:r.averaged_phase_gradient)summary<<','<<x;
   for(auto x:r.averaged_phase_flux)summary<<','<<x;
   summary<<','<<r.effective_energy<<','<<r.averaged_phase_energy<<','<<r.gradient_relative_residual<<','<<r.flux_relative_residual<<','<<r.energy_relative_residual<<'\n';
   for(std::size_t j=0;j<r.phases.size();++j){local<<c<<','<<j;for(auto x:r.phases[j].gradient)local<<','<<x;for(auto x:r.phases[j].flux)local<<','<<x;local<<','<<r.phases[j].energy_density<<'\n';}
  }catch(const std::exception&){summary<<",rejected\n";}
 }
}
