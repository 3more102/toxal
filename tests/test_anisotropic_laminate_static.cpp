#include "toxal/physics/anisotropic_laminate_static.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::physics;
void check(bool ok){if(!ok)throw std::runtime_error("anisotropic laminate control failed");}
template<class F>void rejects(F f){bool ok=false;try{f();}catch(const std::exception&){ok=true;}check(ok);}
int main(){
 const std::array<StaticLaminatePhase,2> p{{{{2,2,2,0,0,0},1},{{8,8,8,0,0,0},1}}};
 for(unsigned n=0;n<3;++n){
  auto r=homogenize_anisotropic_static_laminate(p,n,{1,2,3});
  for(unsigned i=0;i<3;++i)check(std::abs(r.effective_tensor[i]-(i==n?3.2:5))<1e-13);
  check(r.effective_tensor[3]==0&&r.effective_tensor[4]==0&&r.effective_tensor[5]==0);
  check(std::abs(r.phases[0].flux[n]-r.phases[1].flux[n])<1e-13);
 }
 const std::array<StaticLaminatePhase,2> a{{{{4,5,6,1,1,.5},1},{{3,7,8,-.5,1,1.5},3}}};
 auto r=homogenize_anisotropic_static_laminate(a,0,{1,2,3});
 check(r.effective_tensor[3]!=0&&r.effective_tensor[4]!=0&&r.energy_relative_residual<1e-13);
 auto b=a;for(auto& x:b)x.thickness_weight*=1e300;
 auto s=homogenize_anisotropic_static_laminate(b,0,{1,2,3});
 for(unsigned i=0;i<6;++i)check(std::abs(s.effective_tensor[i]-r.effective_tensor[i])<1e-13);
 auto z=homogenize_anisotropic_static_laminate(a,1,{0,0,0});
 check(z.effective_energy==0&&z.averaged_phase_energy==0);
 b=a;b[0].tensor[3]=10;rejects([&]{(void)homogenize_anisotropic_static_laminate(b,0,{1,2,3});});
 b=a;b[0].thickness_weight=-1;rejects([&]{(void)homogenize_anisotropic_static_laminate(b,0,{1,2,3});});
 rejects([&]{(void)homogenize_anisotropic_static_laminate(a,3,{1,2,3});});
 std::cout<<"9 anisotropic laminate groups passed\n";
}
