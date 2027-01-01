#include "toxal/physics/optical_log_frequency_sensitivity.hpp"
#include "toxal/physics/optical_log_sensitivity.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  auto r=normal_log_frequency_sensitivity(w,1,2,{});
  require(r.reflection_derivative==Complex{}&&r.log_transmittance_derivative==0,"bare interface independent of frequency");
  std::array<Layer,1>a{{{1.,w*.25}}};
  r=normal_log_frequency_sensitivity(w,1,1,a);
  require(std::abs(r.transmission_phase_derivative-pi/2)<1e-13&&std::abs(r.log_transmittance_derivative)<1e-13,"matched nondispersive phase slope");
  std::array<Complex,1>dn{Complex{.2,.3}};
  r=normal_log_frequency_sensitivity(w,1,1,a,dn);
  require(std::abs(r.transmission_phase_derivative-1.2*pi/2)<1e-13&&std::abs(r.log_transmittance_derivative+.3*pi)<1e-13,"matched material slope");
  a[0]={Complex{1.3,4.},10000*w};dn={Complex{.25,.5}};
  r=normal_log_frequency_sensitivity(w,1,2,a,dn);
  // Opaque transfer has nonzero interface term; compare analytic halfspace prefactor.
  const Complex n=a[0].index,nd=dn[0];
  const Complex log_t=nd/n-nd/(1.+n)-nd/(n+2.)+Complex{0,2*pi*10000}*(n+nd);
  require(std::abs(r.log_transmittance_derivative-2*log_t.real())<1e-9&&std::abs(r.transmission_phase_derivative-log_t.imag())<1e-9,"opaque dispersive slope");
  std::array<Layer,3>b{{{Complex{1.4,.03},w*.2},{2.1,w*.35},{Complex{1.8,.1},w*.15}}};
  r=normal_log_frequency_sensitivity(w,1.2,1.8,b);
  Complex rp{};double logp=0,phasep=0;
  for(std::size_t j=0;j<b.size();++j){const auto q=normal_log_thickness_sensitivity(w,1.2,1.8,b,j);const double u=2*pi/w*b[j].thickness_m;rp+=u*q.reflection_derivative;logp+=u*q.log_transmittance_derivative;phasep+=u*q.transmission_phase_derivative;}
  require(std::abs(r.reflection_derivative-rp)<1e-12&&std::abs(r.log_transmittance_derivative-logp)<1e-12&&std::abs(r.transmission_phase_derivative-phasep)<1e-12,"all-layer tangent equals weighted thickness chain");
  std::array<Complex,3> d{Complex{.2,.01},Complex{-.1,.04},Complex{.03,-.01}};
  r=normal_log_frequency_sensitivity(w,1.2,1.8,b,d);
  auto lo=b,hi=b;const double h=1e-5;
  for(std::size_t j=0;j<b.size();++j){lo[j].index-=h*d[j];hi[j].index+=h*d[j];}
  // The middle lossless layer has a negative-side gain under this perturbation;
  // use one-sided positive step to keep the declared passive domain.
  const auto l=normal_incidence_log_stack(w,1.2,1.8,b),hr=normal_incidence_log_stack(w*std::exp(-h),1.2,1.8,hi);
  require(std::abs(r.log_transmittance_derivative-(hr.log_transmittance-l.log_transmittance)/h)<1e-3,"coupled material/frequency differential");
  bool invalid=false;try{(void)normal_log_frequency_sensitivity(w,1,1,b,dn);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"slope count invalid");
  std::cout<<"7 log frequency sensitivity test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
