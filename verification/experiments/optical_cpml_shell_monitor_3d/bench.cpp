#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace toxal::optics;
int main(){
 std::cout<<std::setprecision(17);
 for(size_t n:{16,24,32}){
  OpticalFdtd3DGrid g{{n,n,n},{1e-6,1.2e-6,.9e-6},1.7};const double dt=.49e-6/optical_speed_of_light;
  OpticalCpml3DProfile p{{2,2,2},{.7/dt,.4/dt,.8/dt},{.02/dt,.04/dt,.07/dt},{2.,1.5,3.},3};OpticalFdtd3DState f;
  for(size_t a=0;a<3;a++){f.electric[a].resize(n*n*n);f.scaled_magnetic_half[a].resize(n*n*n);for(size_t i=0;i<n*n*n;i++){f.electric[a][i]=.1*std::sin(.17*i+a);f.scaled_magnetic_half[a][i]=.1*std::cos(.21*i-a);}}
  auto q=initialize_optical_cpml_3d(f);
  const size_t steps=60;auto a=std::chrono::steady_clock::now();auto old=solve_optical_fdtd_cpml_3d(g,dt,p,q,steps);auto b=std::chrono::steady_clock::now();
  auto thin=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,steps,{0,steps,10});auto c=std::chrono::steady_clock::now();
  auto dense=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,steps,{0,steps,1});auto d=std::chrono::steady_clock::now();
  if(old.state.field.electric!=thin.simulation.state.field.electric||old.state.electric_memory!=dense.simulation.state.electric_memory||thin.discrete_integral!=dense.discrete_integral)return 1;
  auto sec=[](auto a,auto b){return std::chrono::duration<double>(b-a).count();};
  std::cout<<n<<','<<n*n*n<<','<<steps<<','<<sec(a,b)<<','<<sec(b,c)<<','<<sec(c,d)<<'\n';
 }
}
