#include "toxal/physics/optical_conductive_sheet_stack.hpp"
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
  std::array<SheetStackElement,1>a{ConductiveOpticalSheet{Complex{2.,.5}}};
  auto r=normal_incidence_conductive_sheet_stack(w,1.2,2.1,a);
  Complex g{2.,.5},den=1.2+2.1+g,t=2.4/den;
  require(std::abs(r.response.reflection-(1.2-2.1-g)/den)<1e-13&&std::abs(r.absorbed[0].absorbed_fraction-2./1.2*std::norm(t))<1e-13,"single sheet analytical jump");
  a[0]=ConductiveOpticalSheet{Complex{0.,5.}};
  r=normal_incidence_conductive_sheet_stack(w,1,1,a);
  require(r.absorbed[0].absorbed_fraction==0&&std::abs(r.response.reflectance+r.response.transmittance-1)<1e-13,"reactive sheet no loss");
  a[0]=ConductiveOpticalSheet{Complex{1e-20,0.}};
  r=normal_incidence_conductive_sheet_stack(w,1,1,a);
  require(r.absorbed[0].absorbed_fraction>0&&r.absorbed[0].absorbed_fraction<1e-19,"weak positive loss");
  a[0]=ConductiveOpticalSheet{Complex{1e200,0.}};
  r=normal_incidence_conductive_sheet_stack(w,1,1,a);
  require(r.response.transmittance==0&&std::isfinite(r.response.log_transmittance)&&r.absorbed[0].absorbed_fraction>0,"large admittance log response");
  std::array<SheetStackElement,2>b{ConductiveOpticalSheet{Complex{1.,.2}},ConductiveOpticalSheet{Complex{2.,-.1}}};
  r=normal_incidence_conductive_sheet_stack(w,1,1,b);
  a[0]=ConductiveOpticalSheet{Complex{3.,.1}};auto ref=normal_incidence_conductive_sheet_stack(w,1,1,a);
  require(std::abs(r.response.reflection-ref.response.reflection)<1e-13&&std::abs(r.summed_absorption-ref.summed_absorption)<1e-13,"coincident sheets admittances add");
  std::array<SheetStackElement,2>c{Layer{Complex{1.4,.02},w*.2},Layer{Complex{2.1,.1},w*.3}};
  r=normal_incidence_conductive_sheet_stack(w,1.2,1.8,c);
  std::array<Layer,2>d{std::get<Layer>(c[0]),std::get<Layer>(c[1])};
  auto old=normal_incidence_layer_absorption_log(w,1.2,1.8,d);
  require(std::abs(r.response.reflection-old.response.reflection)<1e-13&&std::abs(r.summed_absorption-old.summed_absorption)<1e-13,"bulk reduction");
  a[0]=ConductiveOpticalSheet{Complex{2.,.3}};r=normal_incidence_conductive_sheet_stack(w,1,1,a);
  const double u=1e-7;std::array<Layer,1>thin{{{passive_index(Complex{1.}-Complex{.3/u,-2./u}),u*w/(2*std::numbers::pi)}}};
  auto q=normal_incidence_log_stack(w,1,1,thin);
  require(std::abs(r.response.reflection-q.reflection)<1e-6,"thin equivalent film convergence");
  std::array<SheetStackElement,2> opaque{Layer{Complex{1.3,4.},1000*w},ConductiveOpticalSheet{2.}};
  r=normal_incidence_conductive_sheet_stack(w,1,1,opaque);
  require(r.absorbed[1].absorbed_fraction==0&&std::isfinite(r.absorbed[1].log_absorbed_fraction),"buried sheet loss log");
  std::cout<<"8 conductive sheet optical test groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
