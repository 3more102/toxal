#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <iostream>
#include <iomanip>
#include <vector>
using namespace toxal::physics;
int main(){
 std::cout<<std::setprecision(17)<<"case,status,leaf,depth,x0,x1,y0,y1,c_lo,c_hi,j_lo,j_hi,solves,hits\n";
 for(int i=0;i<24;i++){
  ThermalAffineCoupon3D c;
  // Two tetrahedra share the face (0,1,3); nodes 0,1,2 anchored, 3,4 free.
  c.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,-1,.5}},{{0,1,2,3},{0,1,3,4}}};
  c.fixed_nodes={0,1,2};
  c.conductivity_modes_W_m_K={{1.,.25},{.5,2.}};
  c.source_modes_W_m3={{4.,8.}};
  c.min_parameters={{.5,.5},{0.}};
  c.max_parameters={{3.,3.},{2.}};
  std::vector<double> source{1.+.125*(i%3)}, w{0,0,0,1.,i%2?-.75:1.};
  std::vector<double> lo{.5, .75},hi{2.5,2.25};
  if(i%4==0)hi=lo;
  if(i%4==1)hi[1]=lo[1];
  ThermalConductivityBoxOptions3D o;o.maximum_leaves=1+(i%6)*4;o.maximum_native_solves=(i%5==0?4:128);o.maximum_leaf_width_K=.05;o.retain_endpoint_coefficients=true;
  auto r=enclose_thermal_conductivity_box_3d(c,source,w,lo,hi,o);
  if(!r.functional_K||!r.compliance_W_K||r.leaves.empty())return 1;
  for(const auto& l:r.leaves)std::cout<<i<<","<<int(r.status)<<","<<l.id<<","<<l.depth<<","<<l.lower_parameters[0]<<","<<l.upper_parameters[0]<<","<<l.lower_parameters[1]<<","<<l.upper_parameters[1]<<","<<l.compliance_W_K.lower<<","<<l.compliance_W_K.upper<<","<<l.functional_K.lower<<","<<l.functional_K.upper<<","<<r.native_solve_attempts<<","<<r.endpoint_cache_hits<<"\n";
 }
}
