#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <chrono>
using namespace toxal::optics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 auto run=[&](std::array<size_t,3> dims,int kind,size_t steps,size_t first,size_t last,size_t stride,bool pulse){
  auto [nx,ny,nz]=dims;
  OpticalFdtd3DGrid g{dims,{1e-6,1.2e-6,.9e-6},1.7};const double dt=.49e-6/optical_speed_of_light;
  OpticalCpml3DProfile p{};
  if(kind==1)p={{2,0,0},{.7/dt,0,0},{0,0,0},{1.5,1,1},3};
  if(kind==2)p={{2,2,2},{.7/dt,.4/dt,.8/dt},{.02/dt,.04/dt,.07/dt},{2.,1.5,3.},3};
  if(kind==3)p={{1,2,1},{0,0,0},{0,0,0},{1,1,1},3};
  if(kind==4)p={{3,2,2},{.7/dt,.4/dt,.8/dt},{.02/dt,.04/dt,.07/dt},{2.,1.5,3.},4};
  size_t n=nx*ny*nz;OpticalFdtd3DState f;
  for(size_t a=0;a<3;a++){
   f.electric[a].resize(n);f.scaled_magnetic_half[a].resize(n);
   for(size_t i=0;i<n;i++){
    if(pulse){
     double x=double(i%nx)-double(nx)/2.,y=double((i/nx)%ny)-double(ny)/2.,z=double(i/(nx*ny))-double(nz)/2.;
     double amp=std::exp(-.3*(x*x+y*y+z*z))*std::cos(.65*x);
     if(a==2)f.electric[a][i]=amp;
     if(a==1)f.scaled_magnetic_half[a][i]=-std::sqrt(g.relative_permittivity)*amp;
    }else{
     f.electric[a][i]=.3*std::sin(.19*i+.8*a)+.1*std::cos(.13*i-.5*a);
     f.scaled_magnetic_half[a][i]=.2*std::cos(.27*i-a);
    }
   }
  }
  auto q=initialize_optical_cpml_3d(f);
  auto start=std::chrono::steady_clock::now();auto r=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,steps,{first,last,stride});
  double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(argc>1){std::cout<<id++<<','<<n<<','<<steps<<','<<stride<<','<<elapsed<<'\n';return;}
  std::cout<<"R,"<<id<<','<<nx<<','<<ny<<','<<nz<<','<<dt<<','<<g.relative_permittivity<<','<<steps<<','<<first<<','<<last<<','<<stride<<','<<kind<<','<<pulse<<','<<r.simulation.initial_energy_proxy<<','<<r.simulation.final_energy_proxy<<'\n';
  for(size_t a=0;a<3;a++)std::cout<<"P,"<<id<<','<<a<<','<<g.spacing_m[a]<<','<<p.thickness_cells[a]<<','<<p.peak_rate_per_s[a]<<','<<p.alpha_rate_per_s[a]<<','<<p.peak_kappa[a]<<','<<p.grading_order<<'\n';
  for(size_t k=0;k<4;k++)std::cout<<"S,"<<id<<','<<k<<','<<r.counts.electric_samples[k]<<','<<r.counts.magnetic_samples[k]<<','<<r.counts.active_histories[k]<<','<<r.discrete_integral[k]<<','<<r.sparse_integral[k]<<','<<r.sampling_difference[k]<<','<<r.sampling_error_bound[k]<<','<<r.maximum_observed_proxy[k]<<'\n';
  for(auto snap:r.snapshots)for(size_t k=0;k<4;k++)std::cout<<"L,"<<id<<','<<snap.step<<','<<k<<','<<snap.field_energy_proxy[k]<<','<<snap.history_sum_squares[k]<<'\n';
  for(size_t i=0;i<n;i++)for(size_t a=0;a<3;a++){
   auto& o=r.simulation.state;std::cout<<"F,"<<id<<','<<i<<','<<a<<','<<f.electric[a][i]<<','<<f.scaled_magnetic_half[a][i]<<','<<o.field.electric[a][i]<<','<<o.field.scaled_magnetic_half[a][i];
   for(size_t b=0;b<2;b++)std::cout<<','<<o.electric_memory[a][b][i]<<','<<o.magnetic_memory_half[a][b][i];
   std::cout<<'\n';
  }
  ++id;
 };
 for(int kind:{0,1,2,3,4})for(size_t stride:{1,5,13})run({9,8,7},kind,61,3,57,stride,false);
 for(size_t stride:{1,9,31})run({13,11,9},2,180,0,180,stride,true);
 run({13,11,9},2,180,50,110,17,true);
 if(argc>1)for(size_t n:{16,24,32})run({n,n,n},2,60,0,60,10,true);
}
