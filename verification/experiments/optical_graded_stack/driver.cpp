#include "toxal/physics/optical_graded_stack.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 std::ofstream s(dir/"summary.csv"),l(dir/"profiles.csv");
 s<<std::setprecision(17)<<"case,family,method,adaptive,subdivisions,evaluations,status,wavelength,incident,exit,rreal,rimag,R,logT,phase,T,dR,dlogT,dphase\n";
 l<<std::setprecision(17)<<"family,i,ereal_left,eimag_left,ereal_right,eimag_right,width\n";
 const double w=650e-9;
 struct Family{double ni,ne;std::vector<LinearDielectricProfile> p;};
 const std::vector<Family> families{
  {1,1.3,{{2.25,2.25,w*.4}}},
  {1,1.3,{{1.5,4.,w*.6}}},
  {1.2,1.8,{{Complex{1.5,.01},Complex{4.,.1},w*.6}}},
  {1.2,2.1,{{Complex{4.,.02},Complex{1e-4,.001},w*.5}}},
  {1,1.8,{{Complex{1.2,.01},Complex{3.4,.05},w*.3},{Complex{2.,.02},Complex{4.5,.1},w*.5}}},
  {1.2,1.5,{{Complex{1.4,.1},Complex{3.4,.5},w*5}}},
  {1,1,{{Complex{1.,4.},Complex{1.,4.},1000*w}}},
  {1.2,1.8,{{Complex{1.3,.01},Complex{1.3,.01},0},{Complex{1.3,.01},Complex{1.8,.03},w*.2}}}
 };
 int id=0;
 for(std::size_t z=0;z<families.size();++z){
  const auto& fam=families[z];
  for(std::size_t j=0;j<fam.p.size();++j){const auto&p=fam.p[j];l<<z<<','<<j<<','<<p.epsilon_left.real()<<','<<p.epsilon_left.imag()<<','<<p.epsilon_right.real()<<','<<p.epsilon_right.imag()<<','<<p.thickness_m<<'\n';}
  for(auto m:{GradedStackMethod::MidpointSecondOrder,GradedStackMethod::CommutatorFreeFourthOrder}){
   for(std::size_t n:{1,2,4,8,16,32,64,128,256}){
    auto r=solve_graded_dielectric_log_stack(w,fam.ni,fam.ne,fam.p,n,m);
    s<<id++<<','<<z<<','<<int(m)<<",0,"<<n<<",1,-1,"<<w<<','<<fam.ni<<','<<fam.ne<<','<<r.reflection.real()<<','<<r.reflection.imag()<<','<<r.reflectance<<','<<r.log_transmittance<<','<<r.transmission_phase_rad<<','<<r.transmittance<<",0,0,0\n";
   }
   GradedRefinementOptions o;o.method=m;o.maximum_subdivisions=512;o.reflection_tolerance=o.log_transmittance_tolerance=o.phase_tolerance_rad=1e-7;
   auto r=refine_graded_dielectric_log_stack(w,fam.ni,fam.ne,fam.p,o);auto b=r.response;
   s<<id++<<','<<z<<','<<int(m)<<",1,"<<r.subdivisions_per_profile<<','<<r.evaluations<<','<<int(r.status)<<','<<w<<','<<fam.ni<<','<<fam.ne<<','<<b.reflection.real()<<','<<b.reflection.imag()<<','<<b.reflectance<<','<<b.log_transmittance<<','<<b.transmission_phase_rad<<','<<b.transmittance<<','<<r.reflection_difference<<','<<r.log_transmittance_difference<<','<<r.phase_difference_rad<<'\n';
  }
 }
 std::cout<<id<<" native graded dielectric cases\n";
}
