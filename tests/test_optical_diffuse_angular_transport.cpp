#include "toxal/physics/optical_diffuse_angular_transport.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  for(auto p:{Polarization::te,Polarization::tm}){
   auto r=integrate_diffuse_optical_angular_transport(w,1,1,p,{});
   require(r.status==DiffuseAngularStatus::ConvergenceEstimate&&r.transmittance>1-1e-13&&r.absorptance==0,"matched diffuse transmission");
   r=integrate_diffuse_optical_angular_transport(w,2,1,p,{});
   require(r.status==DiffuseAngularStatus::ConvergenceEstimate&&r.transmittance>0&&r.transmittance<.25&&std::abs(r.reflectance+r.transmittance-1)<1e-12,"critical escape cone");
   std::array<Layer,1>a{{{Complex{1.3,4.},1000*w}}};
   r=integrate_diffuse_optical_angular_transport(w,1,1,p,a);
   require(r.status==DiffuseAngularStatus::ConvergenceEstimate&&r.transmittance==0&&std::isfinite(r.log_transmittance)&&r.absorptance>0,"opaque angular logT");
   a[0]={Complex{1.5,1e-20},w*.1};
   r=integrate_diffuse_optical_angular_transport(w,1,1,p,a);
   require(r.absorptance>0&&r.absorptance<1e-18,"weak positive integrated absorption");
  }
  DiffuseAngularOptions o;o.maximum_evaluations=24;o.relative_tolerance=1e-12;
  std::array<Layer,1>b{{{Complex{1.3,.2},w*2}}};
  auto r=integrate_diffuse_optical_angular_transport(w,1,1,Polarization::te,b,o);
  require(r.status==DiffuseAngularStatus::BudgetLimit&&r.evaluations==24,"budget limit explicit");
  std::cout<<"9 diffuse angular transport groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
