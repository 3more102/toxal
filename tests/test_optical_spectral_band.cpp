#include "toxal/physics/optical_spectral_band.hpp"
#include <array>
#include <cmath>
#include <iostream>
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
 std::cout<<"9 spectral band groups passed\n";
}
