#include "toxal/physics/optical_incoherent_transport.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  std::array<IncoherentSection,1>a{IncoherentBulkSection{1,10000}};
  auto r=solve_incoherent_optical_transport(w,a);
  require(r.left.transmittance==0&&r.left.log_transmittance==-10000&&r.left.absorptance==1,"bulk opaque log");
  std::array<IncoherentSection,3>b{CoherentIntensitySection{1,1e100,{}},IncoherentBulkSection{1e100,0},CoherentIntensitySection{1e100,1,{}}};
  r=solve_incoherent_optical_transport(w,b);
  require(std::abs(r.left.log_transmittance-(std::log(2.)-100*std::log(10.)))<1e-12&&r.left.absorptance==0,"extreme mirror cavity denominator");
  b={CoherentIntensitySection{1,2,{}},IncoherentBulkSection{2,.25},CoherentIntensitySection{2,1,{}}};
  r=solve_incoherent_optical_transport(w,b);
  const double R=1./9,T=8./9,p=std::exp(-.25),den=1-R*R*p*p;
  require(std::abs(r.left.transmittance-T*T*p/den)<1e-13&&std::abs(r.left.reflectance-(R+T*T*R*p*p/den))<1e-13,"analytic incoherent plate");
  require(std::abs(r.left.reflectance+r.left.transmittance+r.left.absorptance-1)<1e-13,"power closure");
  std::array<IncoherentSection,1>c{CoherentIntensitySection{1.2,2.1,{{Complex{1.4,.03},w*.2},{Complex{2.4,.2},w*.35}}}};
  r=solve_incoherent_optical_transport(w,c);
  auto ref=normal_incidence_stack(w,1.2,2.1,std::get<CoherentIntensitySection>(c[0]).layers);
  require(std::abs(r.left.reflectance-ref.reflectance)<1e-13&&std::abs(r.left.transmittance-ref.transmittance)<1e-13&&std::abs(r.left.absorptance-ref.absorptance)<1e-13,"single coherent block");
  std::array<IncoherentSection,3>d{c[0],IncoherentBulkSection{2.1,10000},CoherentIntensitySection{2.1,1.3,{}}};
  r=solve_incoherent_optical_transport(w,d);
  require(r.left.transmittance==0&&std::isfinite(r.left.log_transmittance)&&r.log_transmission_reciprocity_residual<1e-12,"mixed opaque transmission");
  bool invalid=false;try{d[1]=IncoherentBulkSection{2,0};(void)solve_incoherent_optical_transport(w,d);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"mismatched ports rejected");
  std::cout<<"7 incoherent intensity log groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
