#include "test_framework.hpp"
#include "toxal/physics/passive_dispersion_fit.hpp"
#include <cmath>
using namespace toxal::optics;
namespace {
struct FitFixture {PassiveDispersionModel truth,initial,lo,hi;};
FitFixture mixed(double s){return {
 {1.7,{{.6,.8*s,.08*s},{.35,1.7*s,.15*s}},{{.2,.4*s}}},
 {1.5,{{.5,.72*s,.12*s},{.4,1.85*s,.2*s}},{{.3,.5*s}}},
 {.7,{{.05,.5*s,.02*s},{.05,1.3*s,.03*s}},{{.05,.15*s}}},
 {3.,{{1.2,1.1*s,.3*s},{1.2,2.2*s,.4*s}},{{.8,.7*s}}}};}
std::vector<LorentzPermittivitySample> samples(const PassiveDispersionModel&m,double s,double a,double b,unsigned n){
 std::vector<LorentzPermittivitySample> r;for(unsigned i=0;i<n;++i){double w=(a+(b-a)*i/(n-1))*s;r.push_back({w,evaluate_passive_dispersion(w,m).permittivity,1.});}return r;
}
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(passive_dispersion_mixed_broad_and_scale){
 for(double s:{1e-100,1.,1e100}){
  auto f=mixed(s);auto train=samples(f.truth,s,.1,3.,100),held=samples(f.truth,s,.115,2.915,40);
  auto r=fit_passive_dispersion(train,held,f.initial,f.lo,f.hi);
  TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::LocallyQualified&&r.numerical_rank==9&&r.rank_audit_converged);
  TOXAL_REQUIRE(r.heldout_rms<1e-9&&r.training_rms<1e-9&&r.optimizer_status==PassiveDispersionOptimizerStatus::ProjectedStationary);
  TOXAL_REQUIRE_NEAR(r.model.lorentz[0].resonance_rad_s/s,.8,1e-8);
  TOXAL_REQUIRE_NEAR(r.model.lorentz[1].resonance_rad_s/s,1.7,1e-8);
  TOXAL_REQUIRE_NEAR(r.model.debye[0].relaxation_rate_rad_s/s,.4,1e-8);
  double obj=r.initial_objective;for(auto a:r.trace)if(a.accepted){TOXAL_REQUIRE(a.objective<obj);obj=a.objective;}
 }
}
TOXAL_TEST(passive_dispersion_declines_rank_and_heldout_failure){
 auto f=mixed(1.);auto train=samples(f.truth,1.,.01,.04,100),held=samples(f.truth,1.,.115,2.915,40);
 auto r=fit_passive_dispersion(train,held,f.initial,f.lo,f.hi);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::RankDeficient&&r.numerical_rank<r.parameter_count);
 TOXAL_REQUIRE(r.training_rms<1e-3&&r.heldout_rms>.1);
 auto other=f.truth;other.lorentz[0].strength*=1.2;
 train=samples(f.truth,1.,.1,3.,100);held=samples(other,1.,.115,2.915,40);
 r=fit_passive_dispersion(train,held,f.initial,f.lo,f.hi);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::HeldoutMismatch&&r.numerical_rank==9&&r.training_rms<1e-9&&r.heldout_rms>.1);
 PassiveDispersionFitOptions o;o.maximum_iterations=1;
 held=samples(f.truth,1.,.115,2.915,40);r=fit_passive_dispersion(train,held,f.initial,f.lo,f.hi,o);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::OptimizationIncomplete);
}
TOXAL_TEST(passive_dispersion_order_overlap_and_passivity){
 auto f=mixed(1.);auto train=samples(f.truth,1.,.1,3.,50),held=samples(f.truth,1.,.115,2.915,40);
 auto bad=f.hi;bad.lorentz[0].resonance_rad_s=1.4;
 TOXAL_REQUIRE(rejects([&]{(void)fit_passive_dispersion(train,held,f.initial,f.lo,bad);}));
 auto dup=held;dup.push_back(train[0]);TOXAL_REQUIRE(rejects([&]{(void)fit_passive_dispersion(train,dup,f.initial,f.lo,f.hi);}));
 auto neg=train;neg[0].relative_permittivity={1.,-.01};TOXAL_REQUIRE(rejects([&]{(void)fit_passive_dispersion(neg,held,f.initial,f.lo,f.hi);}));
 PassiveDispersionFitOptions budget;budget.maximum_iterations=10000;budget.maximum_trials_per_iteration=100;
 TOXAL_REQUIRE(rejects([&]{(void)fit_passive_dispersion(train,held,f.initial,f.lo,f.hi,budget);}));
 auto swapped=f.truth;std::swap(swapped.lorentz[0],swapped.lorentz[1]);TOXAL_REQUIRE(rejects([&]{(void)evaluate_passive_dispersion(1.,swapped);}));
 auto a=evaluate_passive_dispersion(0.,f.truth);TOXAL_REQUIRE_NEAR(a.permittivity.real(),2.85,1e-14);TOXAL_REQUIRE_NEAR(a.permittivity.imag(),0.,0.);
}
TOXAL_TEST(passive_dispersion_debye_only_and_close_poles){
 PassiveDispersionModel t{1.5,{},{{.3,.2},{.6,2.}}},i{1.4,{},{{.4,.25},{.5,1.6}}},lo{.5,{},{{.05,.1},{.05,1.}}},hi{3.,{},{{1.,.4},{1.2,4.}}};
 auto tr=samples(t,1.,.03,8.,120),ho=samples(t,1.,.045,7.8,60);auto r=fit_passive_dispersion(tr,ho,i,lo,hi);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::LocallyQualified&&r.numerical_rank==5&&r.heldout_rms<1e-8);
 t={1.5,{},{{.3,.9999},{.6,1.0001}}};i={1.5,{},{{.31,.99988},{.59,1.00012}}};lo={.5,{},{{.05,.9997},{.05,1.00005}}};hi={3.,{},{{1.,.99995},{1.2,1.0003}}};
 tr=samples(t,1.,.03,8.,120);ho=samples(t,1.,.045,7.8,60);r=fit_passive_dispersion(tr,ho,i,lo,hi);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::RankDeficient&&r.numerical_rank<5);
}
TOXAL_TEST(passive_dispersion_active_box_training_mismatch){
 auto f=mixed(1.);f.hi.lorentz[0].strength=.55;
 auto tr=samples(f.truth,1.,.1,3.,100),ho=samples(f.truth,1.,.115,2.915,40);
 PassiveDispersionFitOptions o;o.projected_gradient_tolerance=1e-7;o.maximum_iterations=1000;
 auto r=fit_passive_dispersion(tr,ho,f.initial,f.lo,f.hi,o);
 TOXAL_REQUIRE(r.status==PassiveDispersionFitStatus::TrainingMismatch&&r.optimizer_status==PassiveDispersionOptimizerStatus::ProjectedStationary&&r.active_bounds>0&&r.training_rms>.01);
 TOXAL_REQUIRE_NEAR(r.model.lorentz[0].strength,.55,1e-14);
}
