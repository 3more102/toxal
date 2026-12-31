#include "toxal/physics/optical_fdtd_pml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace toxal::optics;
void require(bool v,const char* m){if(!v)throw std::runtime_error(m);}
int main(){
 try {
  unsigned cases=0;
  for(auto shape:{std::array<std::size_t,3>{4,5,6},std::array<std::size_t,3>{6,4,5}})
  for(double eps:{1.,2.25})for(double C:{.3,.7,.95}){
   const std::array<double,3> dx{10e-9,14e-9,18e-9};
   const double dt=C*std::sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
   const OpticalFdtd3DGrid g{shape,dx,eps};const auto n=shape[0]*shape[1]*shape[2];
   OpticalFdtd3DState state;
   for(std::size_t a=0;a<3;++a){
    state.electric[a].resize(n);state.scaled_magnetic_half[a].resize(n);
    for(std::size_t i=0;i<n;++i){state.electric[a][i]=std::sin(.17*static_cast<double>(i)+.3*static_cast<double>(a));state.scaled_magnetic_half[a][i]=std::cos(.21*static_cast<double>(i)+.2*static_cast<double>(a));}
   }
   const auto split=split_optical_pml_3d(state);
   auto zero=solve_optical_fdtd_pml_3d(g,dt,{},split,31);
   auto ref=solve_optical_fdtd_3d_periodic(g,dt,state,31);
   auto combined=combine_optical_pml_3d(zero.state);
   for(std::size_t a=0;a<3;++a)for(std::size_t i=0;i<n;++i){
    require(std::abs(combined.electric[a][i]-ref.state.electric[a][i])<1e-12,"zero PML E agrees with native Yee");
    require(std::abs(combined.scaled_magnetic_half[a][i]-ref.state.scaled_magnetic_half[a][i])<1e-12,"zero PML G agrees with native Yee");
   }
   const OpticalPml3DProfile profile{{1,1,1},{.2/dt,.35/dt,.5/dt},3};
   const auto whole=solve_optical_fdtd_pml_3d(g,dt,profile,split,51);
   const auto a=solve_optical_fdtd_pml_3d(g,dt,profile,split,20);
   const auto b=solve_optical_fdtd_pml_3d(g,dt,profile,a.state,31);
   require(whole.state.electric==b.state.electric&&whole.state.scaled_magnetic_half==b.state.scaled_magnetic_half,"all twelve split fields restart exactly");
   require(whole.peak_max_split==std::max(a.peak_max_split,b.peak_max_split),"peak diagnostic restart");
   require(whole.final_energy_proxy<10*whole.initial_energy_proxy,"bounded illustrative damped split case");
   ++cases;
  }
  OpticalFdtd3DGrid g{{4,4,4},{1e-8,1e-8,1e-8},1.};
  OpticalFdtd3DState q;for(auto& x:q.electric)x.assign(64,0);for(auto& x:q.scaled_magnetic_half)x.assign(64,0);
  const auto state=split_optical_pml_3d(q);
  const double dt=.6/(optical_speed_of_light*std::sqrt(3.)*1e8);
  OpticalPml3DProfile p{{1,1,1},{.2/dt,.2/dt,.2/dt},3};
  auto zero=solve_optical_fdtd_pml_3d(g,dt,p,state,100);
  require(zero.final_energy_proxy==0&&zero.peak_max_split==0,"zero field remains zero");
  const auto reject=[&](auto f){try{f();}catch(const std::invalid_argument&){return true;}return false;};
  auto bad=p;bad.thickness_cells[0]=2;require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,bad,state,1);}),"overlapping collars");
  bad=p;bad.peak_rate_per_s[0]=-1;require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,bad,state,1);}),"negative damping");
  bad=p;bad.peak_rate_per_s[1]=2.1/dt;require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,bad,state,1);}),"damping step guard");
  bad=p;bad.thickness_cells[2]=0;require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,bad,state,1);}),"disabled axis requires zero rate");
  bad=p;bad.grading_order=0;require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,bad,state,1);}),"grading order");
  require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt*2,p,state,1);}),"3D CFL");
  auto malformed=state;malformed.electric[2][0].pop_back();require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,p,malformed,1);}),"field extent");
  malformed=state;malformed.scaled_magnetic_half[0][1][0]=std::numeric_limits<double>::infinity();require(reject([&]{(void)solve_optical_fdtd_pml_3d(g,dt,p,malformed,1);}),"nonfinite field");
  std::cout<<cases<<" matched split/undamped/restart controls, 9 edge checks passed\n";
  return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
