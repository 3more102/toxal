#include "toxal/physics/anisotropic_laminate_energy_sensitivity.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace toxal::physics;
namespace {
void check(bool ok){if(!ok)throw std::runtime_error("laminate energy sensitivity control failed");}
bool near(double a,double b,double tol=1e-11){return std::abs(a-b)<=tol*std::max({1.,std::abs(a),std::abs(b)});}
template<class F>void rejects(F f){bool ok=false;try{f();}catch(const std::exception&){ok=true;}check(ok);}
}
int main(){
 const std::array<StaticLaminatePhase,2> p{{{{2,2,2,0,0,0},1},{{8,8,8,0,0,0},1}}};
 for(unsigned n=0;n<3;++n){
  StaticLaminateVector g{};g[n]=1;
  auto r=differentiate_anisotropic_static_laminate_energy(p,n,g);
  check(near(r.effective_energy,3.2));
  check(near(r.phases[0].tensor_entries[n],1.28));
  check(near(r.phases[1].tensor_entries[n],.08));
  check(near(r.phases[0].fraction_insertion,-1.92));check(near(r.phases[1].fraction_insertion,1.92));
  check(near(r.phases[0].relative_weight,-.96));check(near(r.phases[1].relative_weight,.96));
 }
 const std::array<StaticLaminatePhase,2> a{{{{4,5,6,1,1,.5},1},{{3,7,8,-.5,1,1.5},3}}};
 for(unsigned n=0;n<3;++n){
  const StaticLaminateVector g{1,-2,3};
  const auto r=differentiate_anisotropic_static_laminate_energy(a,n,g);
  auto b=a;for(auto& x:b)x.thickness_weight*=1e200;
  const auto z=differentiate_anisotropic_static_laminate_energy(b,n,g);
  check(near(z.effective_energy,r.effective_energy));
  check(near(r.phases[0].relative_weight+r.phases[1].relative_weight,0));
  for(unsigned j=0;j<2;++j){
   check(near(z.phases[j].fraction_insertion,r.phases[j].fraction_insertion));
   check(near(z.phases[j].relative_weight,r.phases[j].relative_weight));
   for(unsigned k=0;k<6;++k){
    auto lo=a,hi=a;const double h=1e-4;lo[j].tensor[k]-=h;hi[j].tensor[k]+=h;
    double ref=(homogenize_anisotropic_static_laminate(hi,n,g).effective_energy-homogenize_anisotropic_static_laminate(lo,n,g).effective_energy)/(2*h);
    check(near(r.phases[j].tensor_entries[k],ref,2e-7));
   }
   auto lo=a,hi=a;const double h=1e-4;
   lo[j].thickness_weight*=1-h;hi[j].thickness_weight*=1+h;
   double ref=(homogenize_anisotropic_static_laminate(hi,n,g).effective_energy-homogenize_anisotropic_static_laminate(lo,n,g).effective_energy)/(2*h);
   check(near(r.phases[j].relative_weight,ref,2e-7));
  }
 }
 auto b=a;b[1].thickness_weight=0;
 auto r=differentiate_anisotropic_static_laminate_energy(b,0,{1,2,3});
 check(r.phases[1].relative_weight==0&&r.phases[1].tensor_entries==StaticLaminateTensor{});
 check(r.phases[0].fraction_insertion==0);
 b=a;b[1].tensor=b[0].tensor;
 r=differentiate_anisotropic_static_laminate_energy(b,0,{1,2,3});
 for(auto v:r.phases)check(v.fraction_insertion==0&&v.relative_weight==0);
 r=differentiate_anisotropic_static_laminate_energy(a,2,{0,0,0});
 check(r.effective_energy==0);for(auto v:r.phases)check(v.fraction_insertion==0&&v.relative_weight==0&&v.tensor_entries==StaticLaminateTensor{});
 b=a;b[0].tensor[3]=10;rejects([&]{(void)differentiate_anisotropic_static_laminate_energy(b,0,{1,2,3});});
 b=a;b[0].thickness_weight=-1;rejects([&]{(void)differentiate_anisotropic_static_laminate_energy(b,0,{1,2,3});});
 rejects([&]{(void)differentiate_anisotropic_static_laminate_energy(a,3,{1,2,3});});
 // Base energy stays representable for tiny material, but tensor derivative is g^2.
 const std::array<StaticLaminatePhase,1> small{{{{1e-300,1e-300,1e-300,0,0,0},1}}};
 rejects([&]{(void)differentiate_anisotropic_static_laminate_energy(small,0,{1e200,0,0});});
 std::cout<<"Laminate sensitivity controls passed: three isotropic axes, three anisotropic axes with 42 finite-difference comparisons, zero fraction, identical phases, zero gradient and four invalid/range controls\n";
}
