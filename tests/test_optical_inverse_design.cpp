#include "toxal/physics/optical_inverse_design.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool v,const char*m){if(!v)throw std::runtime_error(m);}
int main(){
 try {
  constexpr double scale=600e-9;
  unsigned checks=0;
  for(double wl:{450e-9,600e-9,900e-9})for(double sub:{1.5,2.1,3.2})for(double shift:{-.1,0.,.2}){
   const std::array n{1.38,2.1,1.62,2.4};
   std::vector<double> d{(0.2+shift)*scale,.15*scale,.3*scale,.11*scale};
   const auto g=normal_transparent_stack_thickness_gradient(wl,1,sub,n,d,scale);
   std::vector<Layer> layers;for(std::size_t i=0;i<n.size();++i)layers.push_back({n[i],d[i]});
   const auto old=normal_incidence_stack(wl,1,sub,layers);
   require(std::abs(old.reflection-g.reflection)<2e-14,"native forward reflection agreement");
   for(std::size_t j=0;j<n.size();++j){
    auto l=layers;constexpr double h=1e-6;
    l[j].thickness_m+=h*scale;double plus=normal_incidence_stack(wl,1,sub,l).reflectance;
    l[j].thickness_m-=2*h*scale;double minus=normal_incidence_stack(wl,1,sub,l).reflectance;
    require(std::abs((plus-minus)/(2*h)-g.reflectance_gradient[j])<2e-7,"analytic thickness derivative");
    ++checks;
   }
  }
  // Zero layer cancels its physical contribution but its directional derivative
  // can be nonzero when other layers introduce phase.
  const std::array n0{1.3,2.};
  const std::array d0{0.,120e-9};
  const auto z=normal_transparent_stack_thickness_gradient(scale,1,1.7,n0,d0,scale);
  std::vector<Layer> l{{1.3,0.},{2.,120e-9}};
  require(std::abs(z.reflectance-normal_incidence_stack(scale,1,1.7,l).reflectance)<1e-14,"zero width value");
  l[0].thickness_m=1e-7*scale;
  require(std::abs((normal_incidence_stack(scale,1,1.7,l).reflectance-z.reflectance)/1e-7-z.reflectance_gradient[0])<2e-5,"zero width one-sided derivative");
  const auto bare=normal_transparent_stack_thickness_gradient(scale,1,1.5,{}, {},scale);
  require(std::abs(bare.reflectance-.04)<1e-15&&bare.reflectance_gradient.empty(),"bare substrate");
  StackDesignBand band;band.length_scale_m=scale;band.incident_index=1;band.exit_index=2.25;band.indices={1.5};
  band.wavelengths_m={scale};band.min_thickness_m={0};band.max_thickness_m={.4*scale};
  StackDesignOptions o;o.projected_gradient_tolerance=1e-9;
  const auto exact=optimize_transparent_stack(band,std::array{.08*scale},o);
  require(exact.status==StackDesignStatus::projected_stationary,"quarterwave stationary");
  require(std::abs(exact.thickness_m[0]-scale/6)<1e-14&&exact.objective.weighted_mean_reflectance<1e-14,"quarterwave antireflection");
  auto failed_options=o;failed_options.initial_step=1000;failed_options.max_step=1000;failed_options.max_backtracks=1;
  const std::array failed_start{.16*scale};
  const auto failed=optimize_transparent_stack(band,failed_start,failed_options);
  require(failed.status==StackDesignStatus::line_search_failed&&failed.history.size()==1&&
      failed.thickness_m[0]==failed_start[0]&&failed.objective_evaluations==2,"failed line search retains input and counts rejection");
  band.max_thickness_m={.12*scale};
  const auto active=optimize_transparent_stack(band,std::array{.05*scale},o);
  require(active.status==StackDesignStatus::projected_stationary&&active.thickness_m[0]==band.max_thickness_m[0],"active bound stationary");
  require(active.objective.gradient[0]<0,"active bound KKT direction");
  band.min_thickness_m=band.max_thickness_m;
  auto fixed=optimize_transparent_stack(band,band.min_thickness_m,o);
  require(fixed.status==StackDesignStatus::projected_stationary&&fixed.objective_evaluations==1,"fixed variable termination");
  band.indices={1.35,1.8,2.05};band.exit_index=2.4;
  band.min_thickness_m={30e-9,30e-9,30e-9};band.max_thickness_m={200e-9,200e-9,200e-9};
  band.wavelengths_m={450e-9,550e-9,650e-9,750e-9};band.weights={1,2,0,3};
  const std::array start{80e-9,90e-9,110e-9};
  const auto initial=evaluate_stack_design(band,start);
  for(std::size_t j=0;j<start.size();++j){auto a=start,b=start;a[j]+=1e-6*scale;b[j]-=1e-6*scale;
   require(std::abs((evaluate_stack_design(band,a).weighted_mean_reflectance-evaluate_stack_design(band,b).weighted_mean_reflectance)/2e-6-initial.gradient[j])<1e-7,"weighted gradient");}
  const auto r=optimize_transparent_stack(band,start,o);
  require(r.objective.weighted_mean_reflectance<initial.weighted_mean_reflectance,"local decrease");
  for(std::size_t j=1;j<r.history.size();++j)
   require(r.history[j].objective<r.history[j-1].objective&&r.history[j].accepted_directional_derivative<0&&
      r.history[j].objective<=r.history[j-1].objective+o.armijo*r.history[j].accepted_directional_derivative+1e-16,"monotonic Armijo accepted line search");
  for(std::size_t j=0;j<r.thickness_m.size();++j)
   require(r.thickness_m[j]>=band.min_thickness_m[j]&&r.thickness_m[j]<=band.max_thickness_m[j],"bounded local solution");
  auto cap=o;cap.max_iterations=1;
  auto capped=optimize_transparent_stack(band,start,cap);
  require(capped.status==StackDesignStatus::iteration_limit,"iteration cap truthful");
  auto reject=[](auto f){try{f();}catch(const std::invalid_argument&){return true;}return false;};
  auto bad=band;bad.weights={0,0,0,0};require(reject([&]{(void)evaluate_stack_design(bad,start);}),"zero weights");
  bad=band;bad.indices[0]=-1;require(reject([&]{(void)evaluate_stack_design(bad,start);}),"negative index");
  bad=band;bad.max_thickness_m[0]=10e-9;require(reject([&]{(void)evaluate_stack_design(bad,start);}),"infeasible thickness");
  bad=band;bad.wavelengths_m[0]=std::numeric_limits<double>::quiet_NaN();require(reject([&]{(void)evaluate_stack_design(bad,start);}),"nonfinite wavelength");
  bad=band;bad.weights.pop_back();require(reject([&]{(void)evaluate_stack_design(bad,start);}),"weights shape");
  std::cout<<checks<<" analytic gradient checks, zero/bare/control, bounded optimization and validation passed\n";
  return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
