#include "toxal/physics/optical_bloch_scan_1d.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <numbers>
#include <limits>
using namespace toxal::optics;
void req(bool v,const char*m){if(!v)throw std::runtime_error(m);}
int main(){try{
 const double w=650e-9;
 for(double ratio:{3.,1.1,1.001,1.00001}){
  std::array<BlochLayer1D,2> l{{{ratio,w/(4*ratio)},{1.,w/4}}};
  BlochScanOptions1D o;o.maximum_unresolved_log_width=1e-8;
  auto r=scan_optical_bloch_1d(.65*w,1.7*w,l,o);
  req(r.intervals.front().lower_wavelength_m==.65*w&&r.intervals.back().upper_wavelength_m==1.7*w,"endpoint coverage");
  req(r.edge_brackets.size()==2,"both observed edges");
  for(size_t i=1;i<r.intervals.size();i++)req(r.intervals[i-1].upper_wavelength_m==r.intervals[i].lower_wavelength_m,"exact contiguous coverage");
  req(r.evaluation_count<=o.maximum_evaluations,"budget");
 }
 std::array<BlochLayer1D,1> uniform{{{1.,w/2}}};
 auto tr=scan_optical_bloch_1d(.9*w,1.1*w,uniform);
 req(tr.edge_brackets.empty(),"homogeneous folded degeneracy not gap");
 BlochScanOptions1D cap;cap.maximum_evaluations=3;
 auto b=scan_optical_bloch_1d(.9*w,1.1*w,uniform,cap);
 req(b.evaluation_count==3&&b.unresolved_log_width>0&&b.edge_brackets.empty(),"budget hold");

 for(const auto& interval:b.intervals)
  if(interval.classification==BlochIntervalClass1D::unresolved)
   req(interval.reason==BlochIntervalReason1D::evaluation_limit,"budget reason");
 auto adjacent=scan_optical_bloch_1d(w,std::nextafter(w,std::numeric_limits<double>::infinity()),uniform);
 req(adjacent.evaluation_count==2&&adjacent.intervals.size()==1&&adjacent.intervals[0].reason==BlochIntervalReason1D::floating_point_limit,"representable-coordinate floor");
 bool rejected=false;try{(void)scan_optical_bloch_1d(w,w,uniform);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"bad interval");

 for(double bad:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
  auto o=BlochScanOptions1D{};o.maximum_unresolved_log_width=bad;
  rejected=false;try{(void)scan_optical_bloch_1d(.9*w,1.1*w,uniform,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"bad width option");
 }
 for(size_t bad:{size_t(0),size_t(2),size_t(1000001)}){
  auto o=BlochScanOptions1D{};o.maximum_evaluations=bad;
  rejected=false;try{(void)scan_optical_bloch_1d(.9*w,1.1*w,uniform,o);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"bad budget option");
 }
 std::array<BlochLayer1D,1> z{{{1.,0.}}};
 rejected=false;try{(void)scan_optical_bloch_1d(.9*w,1.1*w,z);}catch(const std::invalid_argument&){rejected=true;}req(rejected,"zero period");
 std::cout<<"16 directed gap/degeneracy/budget/coordinate/invalid cases passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
