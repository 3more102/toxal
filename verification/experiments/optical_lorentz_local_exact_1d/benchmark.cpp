#include "toxal/physics/optical_lorentz_local_exact_1d.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto st=csv("states.csv","case,steps,eps,delta,omega,gamma,dt,E0,P0,v0,exact_E,exact_P,exact_v,mid_E,mid_P,mid_v,one_E,one_P,one_v,exact_energy_ratio,mid_energy_ratio,exact_envelope,mid_energy_defect");
 auto pr=csv("propagator.csv","case,steps,regime,p11,p12,p21,p22,minimum,maximum,phase,initial_energy,final_energy,returned_energy,returned_error,drift,pass");
 auto co=csv("cost.csv","case,steps,exact_us,exact_peak,mid_us,mid_peak");
 for(int c=0;c<8;++c)for(std::size_t steps:{1u,4u,16u,64u,256u}){
  // exact alpha=4, omega=1e12, critical gamma=4e12
  const double ratios[]={0,0.05,0.999999999,1,1.000000001,10,1e3,1e6};
  LorentzDielectric1D m{1,3,1e12,4e12*ratios[c]};
  double total=1.5e-11,dt=total/steps,dx=4*optical_speed_of_light*dt;
  const double E0=.4,P0=.9,v0=1.2;
  auto one=advance_local_lorentz_fixed_displacement_1d(m,total,E0,P0,v0);
  double E=E0,P=P0,v=v0;bool all=true;LocalLorentzExactResult1D last;
  alloc::start();auto start=std::chrono::steady_clock::now();
  for(std::size_t i=0;i<steps;++i){
   last=advance_local_lorentz_fixed_displacement_1d(m,dt,E,P,v);
   if(!last.computed)return 3;
   all=all&&last.numerical_envelope_pass;
   E=last.electric;P=last.polarization;v=last.scaled_polarization_velocity;
  }
  auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto memory=alloc::stop();
  std::vector<LorentzDielectric1D> mat(2,m);std::vector<double> ee(2,E0),hh(2,0),pp(2,P0),vv(2,v0);
  alloc::start();start=std::chrono::steady_clock::now();
  auto mid=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,mat,ee,hh,pp,vv,steps,{},steps);
  const auto mid_elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mid_memory=alloc::stop();
  double Em=mid.state.electric[0],Pm=mid.state.polarization[0],vm=mid.state.scaled_polarization_velocity[0],D=m.epsilon_infinity*E0+P0,peq=m.strength/(m.epsilon_infinity+m.strength)*D;
  auto energy=[&](double x,double y){return 4*(x-peq)*(x-peq)+y*y;};
  st<<c<<','<<steps<<','<<m.epsilon_infinity<<','<<m.strength<<','<<m.resonance_rad_s<<','<<m.damping_rad_s<<','<<dt<<','<<E0<<','<<P0<<','<<v0<<','<<E<<','<<P<<','<<v<<','<<Em<<','<<Pm<<','<<vm<<','<<one.electric<<','<<one.polarization<<','<<one.scaled_polarization_velocity<<','<<energy(P,v)/energy(P0,v0)<<','<<energy(Pm,vm)/energy(P0,v0)<<','<<all<<','<<mid.maximum_sampled_relative_total_defect<<"\n";
  auto q=advance_local_lorentz_fixed_displacement_1d(m,dt,E0,P0,v0);
  pr<<c<<','<<steps<<','<<int(q.regime);
  for(double f:q.centered_propagator)pr<<','<<f;
  pr<<','<<q.minimum_energy_factor<<','<<q.maximum_energy_factor<<','<<q.phase_argument<<','<<q.initial_centered_energy<<','<<q.final_centered_energy<<','<<q.returned_centered_energy<<','<<q.returned_energy_relative_error<<','<<q.relative_displacement_drift<<','<<q.numerical_envelope_pass<<"\n";
  co<<c<<','<<steps<<','<<elapsed<<','<<memory.peak<<','<<mid_elapsed<<','<<mid_memory.peak<<"\n";
 }
 auto guard=advance_local_lorentz_fixed_displacement_1d({1,3,1e12,0},1,0,1,0);
 if(guard.computed)return 4;
 std::cout<<"40 actual uniform midpoint runs, 40 exact local multi-step runs, 80 diagnostic/one-step calls, one phase abstention\n";
}
