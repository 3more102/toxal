#include "toxal/physics/lorentz_dielectric_fit.hpp"
#include <cmath>
#include <complex>
#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
using namespace toxal::optics;
int main(){
  std::cout<<std::setprecision(17)<<"case,noisy,steps,truth_eps,truth_delta,truth_omega,truth_gamma,fit_eps,fit_delta,fit_omega,fit_gamma,fit_status,local_rank,objective,dt,dx,E,P,V,field_defect,material_defect\n";
  unsigned id=0;
  for(double resonance:{1.2e14,1.4e14,1.6e14})for(bool noisy:{false,true}){
    LorentzDielectric1D truth{2.3,.8,resonance,.15e14};
    std::vector<LorentzPermittivitySample> samples;
    for(unsigned j=0;j<65;++j){
      const double w=(.5+2.*j/64)*1e14, q=w/truth.resonance_rad_s;
      auto y=truth.epsilon_infinity+truth.strength/std::complex<double>(1-q*q,-(truth.damping_rad_s/truth.resonance_rad_s)*q);
      if(noisy)y+=std::complex<double>(.002*std::sin(1.7*j),.001*std::cos(2.1*j));
      samples.push_back({w,y,1.});
    }
    const LorentzFitOptions opts{};
    auto f=fit_lorentz_dielectric(samples,{2.,.5,1.25e14,.25e14},{.5,.01,.8e14,.01e14},{6.,4.,2e14,.8e14},opts);
    if(f.status!=LorentzFitStatus::ProjectedStationary || f.numerical_rank!=4)return 3;
    for(unsigned steps:{100,200,400}){
      constexpr unsigned n=4;const double dx=1e-5,dt=4e-13/steps;
      std::vector<LorentzDielectric1D> mat(n,f.material);std::vector<double> zero(n),src(n*steps);
      for(unsigned k=0;k<steps;++k)for(unsigned i=0;i<n;++i)src[k*n+i]=1e13*dt*std::sin(1.1e14*(k+.5)*dt);
      auto res=solve_driven_lorentz_fdtd_1d_periodic(dx,dt,mat,zero,zero,zero,zero,steps,src,13);
      auto const& m=f.material;auto const& z=res.state;
      std::cout<<id<<','<<noisy<<','<<steps<<','<<truth.epsilon_infinity<<','<<truth.strength<<','<<truth.resonance_rad_s<<','<<truth.damping_rad_s<<','<<m.epsilon_infinity<<','<<m.strength<<','<<m.resonance_rad_s<<','<<m.damping_rad_s<<','<<static_cast<int>(f.status)<<','<<f.numerical_rank<<','<<f.objective<<','<<dt<<','<<dx<<','<<z.electric[0]<<','<<z.polarization[0]<<','<<z.scaled_polarization_velocity[0]<<','<<res.maximum_sampled_relative_total_defect<<','<<res.maximum_sampled_relative_polarization_defect<<'\n';
    }
    ++id;
  }
}
