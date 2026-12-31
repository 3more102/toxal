#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <limits>
using namespace toxal::optics;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){try{
 const size_t n=12,steps=101;const double dx=1e-6,dt=.83*dx/optical_speed_of_light;
 std::vector<LorentzDielectric1D> m(n,{1.2,1.7,1.2e14,2e13});m[0].strength=0;
 std::vector<double> e(n),h(n),p(n),v(n),f(n*steps);
 for(size_t i=0;i<n;i++){e[i]=std::sin(.31*i);h[i]=std::cos(.6*i)*.1;if(i){p[i]=.1*std::cos(.2*i);v[i]=.3*std::sin(.4*i);}}
 for(size_t k=0;k<steps;k++)for(size_t i=0;i<n;i++)f[k*n+i]=.12*std::sin(.3*k+.7*i);
 auto r=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps,f,7);
 req(r.ledger.size()==16&&r.ledger.front().step==0&&r.ledger.back().step==steps,"stride and final record");
 for(auto a:r.ledger){
  req(a.modified_total_energy>=0&&a.modified_field_energy>=0&&a.polarization_potential>=0&&a.polarization_kinetic>=0,"positive modified energy");
  req(a.total_relative_defect<1e-12&&a.polarization_relative_defect<1e-12,"discrete ledgers");
  req(std::abs(a.electric_energy+a.magnetic_half_energy+a.stagger_correction-a.modified_field_energy)<1e-17,"field components");
 }
 req(r.ledger.back().cumulative_source_in>0&&r.ledger.back().cumulative_source_out>0&&r.ledger.back().cumulative_damping>0,"signed work and passive damping");
 auto first=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,49,std::span<const double>(f).first(49*n),9);
 auto second=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,first.state.electric,first.state.scaled_magnetic_half,first.state.polarization,first.state.scaled_polarization_velocity,52,std::span<const double>(f).subspan(49*n),9);
 req(r.state.electric==second.state.electric&&r.state.polarization==second.state.polarization&&r.state.scaled_magnetic_half==second.state.scaled_magnetic_half&&r.state.scaled_polarization_velocity==second.state.scaled_polarization_velocity,"driven exact staggered restart");
 const auto l1=first.ledger.back(),l2=second.ledger.back(),lr=r.ledger.back();
 req(std::abs(l1.cumulative_source_in+l2.cumulative_source_in-lr.cumulative_source_in)<1e-17&&std::abs(l1.cumulative_source_out+l2.cumulative_source_out-lr.cumulative_source_out)<1e-17&&std::abs(l1.cumulative_damping+l2.cumulative_damping-lr.cumulative_damping)<1e-17,"additive restarted work ledger");
 auto a=solve_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps);
 auto b=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps,{},13);
 req(a.electric==b.state.electric&&a.scaled_magnetic_half==b.state.scaled_magnetic_half&&a.polarization==b.state.polarization&&a.scaled_polarization_velocity==b.state.scaled_polarization_velocity&&a.dissipated_energy==b.state.dissipated_energy,"source-free exact old path");
 auto zero=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,0,{},9);req(zero.ledger.size()==1&&zero.state.electric==e,"zero steps");
 auto bad=[&](auto ff,size_t stride){try{(void)solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps,ff,stride);return false;}catch(const std::invalid_argument&){return true;}};
 req(bad(std::span<const double>(f).first(f.size()-1),1),"bad source length");
 req(bad(std::span<const double>(f),0),"zero stride");
 f[0]=std::numeric_limits<double>::infinity();req(bad(std::span<const double>(f),1),"nonfinite source");
 // Nondispersive source with spatially uniform field: use exact
 // displacement conservation and source work (no magnetic curl).
 std::fill(m.begin(),m.end(),LorentzDielectric1D{2,0,0,0});
 std::fill(e.begin(),e.end(),1.);std::fill(h.begin(),h.end(),0.);std::fill(p.begin(),p.end(),0.);std::fill(v.begin(),v.end(),0.);
 std::fill(f.begin(),f.end(),.2);
 auto u=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,m,e,h,p,v,steps,f,100);
 for(double z:u.state.electric)req(std::abs(z-11.1)<1e-12,"forced zero pole analytic");
 req(u.state.dissipated_energy==0&&u.ledger.back().polarization_balance_defect==0,"no oscillator ledger");
 req(u.maximum_sampled_relative_total_defect<1e-12,"nondispersive energy");
 std::cout<<"Native driven source, open/closed ledger, component energy, exact prior path and reject controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
