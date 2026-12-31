#include "toxal/physics/optical_lorentz_local_exact_1d.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
void req(bool v,const char*m){if(!v)throw std::runtime_error(m);}
int main(){try{
 const LorentzDielectric1D undamped{2,2,1e12,0};
 const double dt=std::numbers::pi/(2*std::sqrt(2.)*1e12);
 auto x=advance_local_lorentz_fixed_displacement_1d(undamped,dt,0,1,0);
 req(x.computed&&x.numerical_envelope_pass&&x.regime==LocalLorentzRegime1D::Underdamped,"undamped quarter phase");
 req(std::abs(x.polarization-.5)<1e-14&&std::abs(x.scaled_polarization_velocity+std::sqrt(.5))<1e-14,"quarter phase analytic");
 req(std::abs(x.maximum_energy_factor-1)<1e-14&&std::abs(x.minimum_energy_factor-1)<1e-14,"energy preservation");
 auto y=advance_local_lorentz_fixed_displacement_1d(undamped,dt,x.electric,x.polarization,x.scaled_polarization_velocity);
 req(std::abs(y.polarization)<1e-14&&std::abs(y.electric-.5)<1e-14,"half phase composition");
 const LorentzDielectric1D over{1,1,1e12,1e20};
 auto a=advance_local_lorentz_fixed_displacement_1d(over,1e-12,0,1,0);
 req(a.computed&&a.numerical_envelope_pass&&a.regime==LocalLorentzRegime1D::Overdamped,"stiff over damping");
 req(a.centered_energy_ratio<=1&&a.centered_propagator[0]>.999999&&std::abs(a.centered_propagator[3])<1e-12,"slow-fast separation");
 const LorentzDielectric1D critical{1,3,1e12,4e12};
 auto c=advance_local_lorentz_fixed_displacement_1d(critical,2e-12,0,1,0);
 req(c.regime==LocalLorentzRegime1D::Critical&&c.numerical_envelope_pass,"critical");
 req(std::abs(c.centered_propagator[0]-5*std::exp(-4.))<1e-14,"critical exact");
 auto z=advance_local_lorentz_fixed_displacement_1d(critical,0,3,4,5);
 req(z.computed&&z.electric==3&&z.polarization==4&&z.scaled_polarization_velocity==5,"zero step");
 auto zero=advance_local_lorentz_fixed_displacement_1d({1,0,0,0},1,2,0,0);
 req(zero.computed&&zero.electric==2&&zero.initial_centered_energy==0,"zero pole");
 auto abstained=advance_local_lorentz_fixed_displacement_1d(undamped,1,0,1,0);
 req(!abstained.computed&&abstained.phase_argument>1e8,"phase guard");
 bool bad=false;try{(void)advance_local_lorentz_fixed_displacement_1d({1,1,1,-1},1,0,1,0);}catch(const std::invalid_argument&){bad=true;}
 req(bad,"negative damping reject");
 std::cout<<"8 native local exact regime, envelope, composition and reject controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
