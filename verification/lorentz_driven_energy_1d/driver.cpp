#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
using namespace toxal::optics;
int main(int argc,char**){
 std::cout<<std::setprecision(17);size_t id=0;
 auto run=[&](size_t n,size_t steps,double ratio,int kind,double amp,size_t stride){
  double dx=1e-6,dt=ratio*dx/optical_speed_of_light;
  if(kind==3){dx=1e-5;dt=4e-13/steps;}
  std::vector<LorentzDielectric1D> m(n);
  std::vector<double> e(n),h(n),p(n),v(n),src(n*steps);
  for(size_t i=0;i<n;i++){
   if(kind==3)m[i]={1.6,2.1,1.2e14,3e13};
   else {
    m[i]={1.1+.04*(i%11),kind==2?0.:.1+.2*(i%7),kind==1?3e16:1e14*(1+.15*(i%5)),kind==0?0.:1e13*(1+i%3)};
    if(kind!=2&&i%5==0)m[i].strength=0;
    e[i]=amp*std::sin(.3*i+.2);h[i]=amp*.3*std::cos(.7*i);
    if(m[i].strength>0){p[i]=amp*.2*std::sin(.37*i);v[i]=amp*.1*std::cos(.43*i);}
   }
  }
  for(size_t t=0;t<steps;t++)for(size_t i=0;i<n;i++){
   if(kind==3)src[t*n+i]=1e13*dt*std::sin(1.1e14*(t+.5)*dt);
   else src[t*n+i]=amp*.04*std::sin(.19*t+.7*i)*std::cos(.1*i-.23*t);
  }
  auto start=std::chrono::steady_clock::now();
  auto result=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps,src,stride);
  double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(argc>1){std::cout<<id++<<','<<n<<','<<steps<<','<<stride<<','<<elapsed<<'\n';return;}
  std::cout<<"R,"<<id<<','<<n<<','<<steps<<','<<dx<<','<<dt<<','<<kind<<','<<stride<<','<<amp<<','<<result.maximum_sampled_relative_total_defect<<','<<result.maximum_sampled_relative_polarization_defect<<'\n';
  for(size_t i=0;i<n;i++)std::cout<<"I,"<<id<<','<<i<<','<<m[i].epsilon_infinity<<','<<m[i].strength<<','<<m[i].resonance_rad_s<<','<<m[i].damping_rad_s<<','<<e[i]<<','<<h[i]<<','<<p[i]<<','<<v[i]<<'\n';
  for(size_t t=0;t<steps;t++)for(size_t i=0;i<n;i++)std::cout<<"F,"<<id<<','<<t<<','<<i<<','<<src[t*n+i]<<'\n';
  for(auto a:result.ledger)std::cout<<"L,"<<id<<','<<a.step<<','<<a.electric_energy<<','<<a.magnetic_half_energy<<','<<a.stagger_correction<<','<<a.polarization_potential<<','<<a.polarization_kinetic<<','<<a.modified_field_energy<<','<<a.modified_total_energy<<','<<a.cumulative_source_in<<','<<a.cumulative_source_out<<','<<a.cumulative_damping<<','<<a.cumulative_material_exchange<<','<<a.total_balance_defect<<','<<a.polarization_balance_defect<<','<<a.total_relative_defect<<','<<a.polarization_relative_defect<<'\n';
  for(size_t i=0;i<n;i++)std::cout<<"O,"<<id<<','<<i<<','<<result.state.electric[i]<<','<<result.state.scaled_magnetic_half[i]<<','<<result.state.polarization[i]<<','<<result.state.scaled_polarization_velocity[i]<<'\n';
  ++id;
 };
 for(int kind:{0,1,2})for(double ratio:{.3,.95,1.047})for(double amp:{1e-6,1.,1e6})run(17,89,ratio,kind,amp,7);
 for(size_t steps:{100,200,400,800})run(4,steps,.3,3,1.,13);
 if(argc>1)for(size_t n:{1000,10000,50000})run(n,100,.5,1,1.,10);
}
