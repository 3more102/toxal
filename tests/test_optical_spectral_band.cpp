#include "toxal/physics/optical_spectral_band.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void check(bool ok){if(!ok)throw std::runtime_error("spectral band check failed");}
template<class F>void rejects(F f){bool ok=false;try{f();}catch(const std::invalid_argument&){ok=true;}check(ok);}
int main(){
 const std::array<SpectralKnot,3> s{{{1e6,0},{2e6,2},{3e6,0}}};
 auto bare=integrate_optical_spectral_band(1,1,{},s);
 check(bare.reflection.fraction==0&&std::isnan(bare.reflection.conditional_mean_inverse_wavelength));
 check(std::abs(bare.transmission.fraction-1)<1e-14&&std::abs(bare.transmission.conditional_mean_inverse_wavelength-2e6)<1e-6);
 auto step=integrate_optical_spectral_band(1,2,{},s);
 check(std::abs(step.reflection.fraction-1./9)<1e-14);
 const std::array<Layer,2> a{{{{1.5,.1},3e-7},{{2,.2},5e-7}}};
 auto r=integrate_optical_spectral_band(1,1.3,a,s);
 check(r.absorption.size()==2&&r.absorption[0].fraction>0&&std::abs(r.power_balance_residual)<1e-12);
 check(r.status==SpectralBandStatus::ConvergenceEstimate&&r.evaluations<=20000);
 auto scaled=s;for(auto& k:scaled)k.density*=1e200;
 auto x=integrate_optical_spectral_band(1,1.3,a,scaled);
 check(std::abs(x.transmission.fraction-r.transmission.fraction)<1e-14);
 auto invalid=s;invalid[1].inverse_wavelength=invalid[0].inverse_wavelength;
 rejects([&]{(void)integrate_optical_spectral_band(1,1,{},invalid);});
 invalid=s;for(auto& k:invalid)k.density=0;
 rejects([&]{(void)integrate_optical_spectral_band(1,1,{},invalid);});
 SpectralBandOptions o;o.maximum_evaluations=24;
 rejects([&]{(void)integrate_optical_spectral_band(1,1,a,s,o);});
 const std::array<SpectralKnot,2> narrow{{{1e6,1},{1.001e6,1}}};
 const std::array<Layer,1> thick{{{{1,1},.001}}};
 auto t=integrate_optical_spectral_band(1,1,thick,narrow);
 check(t.transmission.fraction==0&&std::isfinite(t.transmission.log_fraction)&&t.transmission.conditional_mean_inverse_wavelength>1e6);
 // Thin lossless dielectric film in identical exterior media:
 // R(k) = pi² (n²-1)² d² k² + O((kd)^4).
 // In this range the omitted term is far below binary64 precision.
 const std::array<SpectralKnot,2> uniform{{{1.,1.},{2.,1.}}};
 for(double d:{1e-160,1e-200,1e-300}){
     const std::array<Layer,1> film{{{{2.,0.},d}}};
     auto q=integrate_optical_spectral_band(1.,1.,film,uniform);
     const double expected_log=2*(std::log(std::numbers::pi)+std::log(3.)+std::log(d))+std::log(7./3.);
     check(std::isfinite(q.reflection.log_fraction)&&std::abs(q.reflection.log_fraction-expected_log)<1e-11);
     check(std::abs(q.reflection.conditional_mean_inverse_wavelength-45./28.)<1e-12);
     check(std::abs(q.transmission.fraction-1.)<1e-14);
     if(d<1e-180)check(q.reflection.fraction==0.);
     const std::array<SpectralKnot,2> ramp{{{1.,0.},{2.,1.}}};
     auto p=integrate_optical_spectral_band(1.,1.,film,ramp);
     check(std::abs(p.reflection.log_fraction-expected_log-std::log((17./6.)/(7./3.)))<1e-11);
     check(std::abs(p.reflection.conditional_mean_inverse_wavelength-147./85.)<1e-12);
 }
 std::cout<<"10 spectral band groups passed (including thin-film subnormal/log moment controls)\n";
}
