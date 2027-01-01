#include "toxal/physics/optical_uniaxial_log_stack.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  for(auto p:{Polarization::te,Polarization::tm}){
   const Complex n{1.4,.03},eps=n*n;
   std::array<UniaxialDielectricLayer,1>a{{{eps,eps,w*.3}}};
   std::array<Layer,1>b{{{n,w*.3}}};
   auto r=uniaxial_dielectric_log_stack(w,2,2.1,.8,p,a);
   auto ref=oblique_incidence_log_stack(w,2,2.1,.8,p,b);
   require(std::abs(r.log_transmittance-ref.log_transmittance)<1e-12&&std::abs(r.reflection-ref.reflection)<1e-12,"isotropic reduction");
   a[0]={4.,1.,w*.25};
   r=uniaxial_dielectric_log_stack(w,2,2,1,p,a);
   require(std::abs(r.reflectance+r.transmittance-1)<1e-12,"internal extraordinary cutoff finite");
   r=uniaxial_dielectric_log_stack(w,2,1,1,p,a);
   require(r.exit_kind==ExitWaveKind::Critical&&r.transmittance==0&&r.phase_defined==(p==Polarization::te),"exact critical exit");
   a[0]={Complex{2.,.5},Complex{.5,.001},10000*w};
   r=uniaxial_dielectric_log_stack(w,2,2,1.5,p,a);
   require(r.transmittance==0&&std::isfinite(r.log_transmittance)&&r.log_transmittance<0&&r.reflectance<1,"passive extraordinary decaying branch");
  }
  std::array<UniaxialDielectricLayer,1>a{{{4.,1.,w*.2}}};
  auto t=uniaxial_dielectric_log_stack(w,2,2,1.2,Polarization::te,a);
  auto m=uniaxial_dielectric_log_stack(w,2,2,1.2,Polarization::tm,a);
  require(std::abs(t.log_transmittance-m.log_transmittance)>.1,"ordinary and extraordinary response distinguishable");
  a[0].epsilon_z={-1.,.1};bool invalid=false;
  try{(void)uniaxial_dielectric_log_stack(w,2,2,1,Polarization::tm,a);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"hyperbolic model explicitly unsupported");
  std::cout<<"10 uniaxial dielectric stack groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
