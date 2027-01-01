#include "toxal/physics/anisotropic_laminate_energy_sensitivity.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <limits>
#include <vector>
using namespace toxal::physics;
namespace {
template<class V>void row(std::ostream& o,const V& v){for(auto x:v)o<<','<<x;}
}
int main(int argc,char** argv){
 if(argc!=2)return 2;
 std::filesystem::path p=argv[1];std::filesystem::create_directories(p);
 std::ofstream cases(p/"cases.csv"),inputs(p/"phases.csv"),outputs(p/"derivatives.csv");
 for(auto* o:{&cases,&inputs,&outputs})*o<<std::setprecision(17);
 cases<<"case,normal,gx,gy,gz,nphases,status,energy\n";
 inputs<<"case,phase,w,xx,yy,zz,xy,xz,yz\n";
 outputs<<"case,phase,dxx,dyy,dzz,dxy,dxz,dyz,insertion,relative_weight\n";
 unsigned id=0,valid=0,rejected=0;
 for(unsigned n=0;n<3;++n)for(unsigned fam=0;fam<6;++fam)for(unsigned scale=0;scale<8;++scale){
  const unsigned count=fam==0?1:2+fam%2;
  std::vector<StaticLaminatePhase> ps;
  double wscale=std::ldexp(1.,scale==2?300:scale==3?-300:0);
  for(unsigned j=0;j<count;++j){
   double k=std::ldexp(1.,scale==4?400:scale==5?-400:scale==6?(j%2?20:-20):scale==7?(j%2?-25:25):0);
   StaticLaminateTensor a{(4.+j)*k,(5.+2*j)*k,(7.+j)*k,((j%2)?-.5:1.)*k,((j%2)?1.5:-.5)*k,.25*k};
   if(fam==1)a={2*k,2*k,2*k,0,0,0};
   if(fam==2)a={double(j+1)*k,double(j+1)*k,double(j+1)*k,0,0,0};
   if(fam==3&&j==count-1) a={5*k,7*k,8*k,-1*k,.5*k,-.25*k};
   double w=(fam==4&&j==count-1?0.:double(j+1))*wscale;
   ps.push_back({a,w});
  }
  StaticLaminateVector g = fam==0?StaticLaminateVector{1,-2,3}:fam==5?StaticLaminateVector{0,0,0}:StaticLaminateVector{1,-.75,2};
  // signed normal and tangential fields, exact dyadic inputs.
  if(scale==1)g[n]*=-1;
  for(unsigned j=0;j<count;++j){inputs<<id<<','<<j<<','<<ps[j].thickness_weight;row(inputs,ps[j].tensor);inputs<<'\n';}
  cases<<id<<','<<n;row(cases,g);cases<<','<<count;
  try{
   auto q=differentiate_anisotropic_static_laminate_energy(ps,n,g);
   cases<<",0,"<<q.effective_energy<<'\n';++valid;
   for(unsigned j=0;j<count;++j){auto d=q.phases[j];outputs<<id<<','<<j;row(outputs,d.tensor_entries);outputs<<','<<d.fraction_insertion<<','<<d.relative_weight<<'\n';}
  }catch(const std::exception& e){cases<<",1,0\n";++rejected;std::cerr<<"case "<<id<<" rejected "<<e.what()<<'\n';}
  ++id;
 }
 // Deliberate invalid tensor, weights, and representability controls are separate.
 auto control=[&](std::vector<StaticLaminatePhase> v,StaticLaminateVector g,unsigned n){
  bool bad=false;try{(void)differentiate_anisotropic_static_laminate_energy(v,n,g);}catch(const std::exception&){bad=true;}
  if(!bad)throw std::runtime_error("invalid/overflow control accepted");
 };
 control({{{2,2,2,3,0,0},1}},{1,0,0},0);
 control({{{2,2,2,0,0,0},0}},{1,0,0},0);
 control({{{2,2,2,0,0,0},-1}},{1,0,0},0);
 control({{{1e-300,1e-300,1e-300,0,0,0},1}},{1e200,0,0},0);
 control({{{2,2,2,0,0,0},1}},{1,0,0},3);
 std::cout<<id<<" synthetic laminate sensitivity cases "<<valid<<" resolved "<<rejected<<" withheld; five invalid/range controls rejected\n";
}
