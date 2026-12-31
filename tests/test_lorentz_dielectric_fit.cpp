#include "test_framework.hpp"
#include "toxal/physics/lorentz_dielectric_fit.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
using namespace toxal::optics;
namespace {
LorentzDielectric1D truth{2.3,.8,1.4e15,.15e15};
std::vector<LorentzPermittivitySample> data(){
 std::vector<LorentzPermittivitySample>s;for(unsigned i=0;i<=64;++i){auto w=(.5+2.*i/64)*1e15;auto d=evaluate_lorentz_dielectric(w,truth);s.push_back({w,d.permittivity,1.});}return s;
}
}
TOXAL_TEST(lorentz_dielectric_fit_recovers_passive_exact_pole){
 auto s=data();auto r=fit_lorentz_dielectric(s,{2.,.5,1.25e15,.25e15},{.5,.01,.8e15,.01e15},{6.,4.,2.e15,.8e15});
 TOXAL_REQUIRE(r.status==LorentzFitStatus::ProjectedStationary);
 TOXAL_REQUIRE(r.objective<1e-20&&r.numerical_rank==4);
 TOXAL_REQUIRE_NEAR(r.material.epsilon_infinity,truth.epsilon_infinity,1e-8);
 TOXAL_REQUIRE_NEAR(r.material.strength,truth.strength,1e-8);
 TOXAL_REQUIRE_NEAR(r.material.resonance_rad_s/truth.resonance_rad_s,1.,1e-8);
 TOXAL_REQUIRE_NEAR(r.material.damping_rad_s/truth.damping_rad_s,1.,1e-8);
 double prior=r.initial_objective;for(auto t:r.trace)if(t.accepted){TOXAL_REQUIRE(t.objective<prior);prior=t.objective;}
}
TOXAL_TEST(lorentz_dielectric_fit_log_derivative_and_scale_invariance){
 for(double scale:{1e-100,1.,1e100}){
  LorentzDielectric1D m{2.3,.8,1.4*scale,.15*scale};auto e=evaluate_lorentz_dielectric(1.2*scale,m);
  for(unsigned j=0;j<4;++j){
   auto l=m,h=m;auto change=[&](LorentzDielectric1D& v,double f){switch(j){case 0:v.epsilon_infinity*=f;break;case 1:v.strength*=f;break;case 2:v.resonance_rad_s*=f;break;case 3:v.damping_rad_s*=f;break;}};
   change(l,std::exp(-1e-6));change(h,std::exp(1e-6));
   auto fd=(evaluate_lorentz_dielectric(1.2*scale,h).permittivity-evaluate_lorentz_dielectric(1.2*scale,l).permittivity)/(2e-6);
   TOXAL_REQUIRE(std::abs(fd-e.log_derivative[j])<1e-7);
  }
  TOXAL_REQUIRE(e.permittivity.imag()>0.);
 }
}
TOXAL_TEST(lorentz_dielectric_fit_rejects_active_and_undamped_singularity){
 bool rejected=false;try{(void)evaluate_lorentz_dielectric(1.,{2.,1.,1.,-.1});}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
 rejected=false;try{(void)evaluate_lorentz_dielectric(1.,{2.,1.,1.,0.});}catch(const std::domain_error&){rejected=true;}TOXAL_REQUIRE(rejected);
 auto e=evaluate_lorentz_dielectric(1.,{2.,0.,1.,0.});TOXAL_REQUIRE(e.permittivity==std::complex<double>(2.,0.));
 auto s=data();s[0].relative_permittivity={2.,-.1};rejected=false;
 try{(void)fit_lorentz_dielectric(s,{2.,.5,1.25e15,.25e15},{.5,.01,.8e15,.01e15},{6.,4.,2.e15,.8e15});}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
}
TOXAL_TEST(lorentz_dielectric_fit_bounds_and_iteration_limit){
 auto s=data();LorentzFitOptions o;o.maximum_iterations=1;
 auto r=fit_lorentz_dielectric(s,{2.,.5,1.25e15,.25e15},{.5,.01,.8e15,.01e15},{6.,4.,2.e15,.8e15},o);
 TOXAL_REQUIRE(r.status!=LorentzFitStatus::ProjectedStationary);
 TOXAL_REQUIRE(r.material.strength>=.01&&r.material.strength<=4&&r.material.resonance_rad_s>=.8e15&&r.material.resonance_rad_s<=2e15);
}

TOXAL_TEST(lorentz_dielectric_fit_active_strength_bound_reduces_remaining_coordinates){
 auto s=data();LorentzFitOptions o;o.projected_gradient_tolerance=1e-7;
 auto r=fit_lorentz_dielectric(s,{2.,.5,1.25e15,.25e15},{.5,.01,.8e15,.01e15},{6.,.55,2.e15,.8e15},o);
 TOXAL_REQUIRE(r.status==LorentzFitStatus::ProjectedStationary&&r.material.strength==.55);
 TOXAL_REQUIRE(r.objective<.175&&r.projected_gradient_inf<=o.projected_gradient_tolerance);
}
