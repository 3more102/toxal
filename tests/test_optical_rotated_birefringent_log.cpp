#include "toxal/physics/optical_rotated_birefringent_log.hpp"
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
  auto r=normal_rotated_birefringent_log_stack(w,1,1,{},1.,0.);
  require(r.status==RotatedStackStatus::Resolved&&r.transmission->power==1&&r.transmission->s1==1,"empty identity");
  std::array<RotatedDielectricLayer,1>a{{{Complex{2.25,.1},Complex{2.25,.1},.7,w*.4}}};
  r=normal_rotated_birefringent_log_stack(w,1,1,a,1.,1.);
  require(r.status==RotatedStackStatus::Resolved&&std::abs(r.transmission->s2-1)<1e-12,"rotated isotropic limit");
  a[0]={Complex{2.25,.1},Complex{4.,.2},0,w*.4};
  r=normal_rotated_birefringent_log_stack(w,1,1,a,1.,0.);
  std::array<Layer,1>b{{{passive_index(a[0].epsilon_1),w*.4}}};auto old=normal_incidence_log_stack(w,1,1,b);
  require(std::abs(r.transmission->log_power-old.log_transmittance)<1e-12&&std::abs(r.transmission->s1-1)<1e-12,"aligned scalar reduction");
  a[0].axis_angle_rad=pi/4;r=normal_rotated_birefringent_log_stack(w,1,1,a,1.,0.);
  require(r.status==RotatedStackStatus::Resolved&&std::abs(r.transmission->s3)>.05,"rotated cross polarization");
  a[0]={Complex{2.,4.},Complex{2.,8.},0,1000*w};
  r=normal_rotated_birefringent_log_stack(w,1,1,a,1.,1.);
  require(r.status==RotatedStackStatus::Resolved&&r.transmission->power==0&&std::isfinite(r.transmission->log_power)&&r.transmission->s1>1-1e-12,"aligned opaque differential modes");
  a[0].axis_angle_rad=.3;r=normal_rotated_birefringent_log_stack(w,1,1,a,1.,1.);
  require(r.status!=RotatedStackStatus::Resolved&&!r.transmission,"rotated opaque rank-loss abstention");
  std::array<RotatedDielectricLayer,2>c{{{2.2,3.1,.2,w*.2},{2.5,4.,-.4,w*.3}}};
  r=normal_rotated_birefringent_log_stack(w,1,1,c,Complex{.3,.2},Complex{.5,-.1});
  require(r.status==RotatedStackStatus::Resolved&&std::abs(r.unaccounted_power)<1e-12,"lossless coupled energy");
  bool invalid=false;try{r=normal_rotated_birefringent_log_stack(w,1,1,c,0.,0.);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"zero input rejected");
  std::cout<<"8 rotated birefringent log groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
