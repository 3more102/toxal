#include "toxal/physics/optical_circular_polarization_log.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9;
  auto r=normal_circular_polarization_log_stack(w,1,1,{},1.,0.);
  require(!r.reflection.polarization_defined&&r.transmission.polarization_defined&&std::abs(r.transmission.s1-1)<1e-13,"matched linear reflection undefined");
  std::array<CircularDielectricLayer,1>a{{{Complex{2.25,.1},Complex{2.25,.1},w*.4}}};
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,1.);
  require(std::abs(r.transmission.s2-1)<1e-13&&std::abs(r.transmission.s1)<1e-13&&std::abs(r.transmission.s3)<1e-13,"isotropic preserves linear Jones");
  a[0]={Complex{2.25,.2},Complex{2.89,.1},w*.5};
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,Complex{0,1});
  require(std::abs(r.transmission.s3-1)<1e-13&&std::abs(r.transmission.s1)<1e-13&&std::abs(r.transmission.s2)<1e-13,"pure circular eigenchannel");
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,0.);
  const double phase=r.plus.transmission_phase_rad-r.minus.transmission_phase_rad;
  require(std::abs(std::atan2(-r.transmission.s2,r.transmission.s1)-phase)<1e-12,"differential circular phase");
  a[0]={Complex{2.,4.},Complex{2.,8.},1000*w};
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,0.);
  require(r.transmission.power==0&&std::isfinite(r.transmission.log_power)&&r.transmission.polarization_defined&&r.transmission.s3>1-1e-12,"opaque dichroic polarization");
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,Complex{0,-1});
  require(r.transmission.power==0&&std::abs(r.transmission.s3+1)<1e-13,"dark pure circular channel retains state");
  a[0]={Complex{2.,1e-20},Complex{3.,2e-20},w*.2};
  r=normal_circular_polarization_log_stack(w,1,1,a,1.,0.);
  require(r.absorptance>0&&r.absorptance<1e-18&&std::abs(r.power_balance_residual)<1e-12,"weak absorption retained");
  bool invalid=false;try{(void)normal_circular_polarization_log_stack(w,1,1,a,0.,0.);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"zero Jones input rejected");
  std::cout<<"8 circular polarization log groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
