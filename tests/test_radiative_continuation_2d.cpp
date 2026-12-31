#include "test_framework.hpp"
#include "radiative_continuation_fixture.hpp"
#include <cmath>
#include <limits>
using namespace continuation_fixture;
namespace {
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
auto run(const PathFixture& f,const RadiativeContinuationOptions2D& o){
 return continue_radiative_steady_heat_2d(f.spatial,f.start,f.end,f.initial,o);
}
}
TOXAL_TEST(radiative_continuation_secant_succeeds_bounded_corrector){
 auto f=path(8,4,3);auto o=controls();
 auto direct=solve_radiative_steady_heat_2d(f.target.p,f.target.law,f.initial,o.corrector);
 TOXAL_REQUIRE(direct.status==RadiativeSteadyHeat2DStatus::NewtonLimit);
 auto sec=run(f,o);o.use_secant_predictor=false;auto warm=run(f,o);
 TOXAL_REQUIRE(sec.status==RadiativeContinuationStatus2D::TargetReached&&warm.status==RadiativeContinuationStatus2D::TargetReached);
 TOXAL_REQUIRE(sec.last_accepted_lambda==1.&&sec.attempts.size()<warm.attempts.size());
 TOXAL_REQUIRE(sec.last_accepted_solution.has_value()&&sec.accepted.front().lambda==0.);
 double last=-1.;
 for(const auto& a:sec.accepted){TOXAL_REQUIRE(a.lambda>last&&a.maximum_cell_residual_W<=a.cell_residual_limit_W);last=a.lambda;}
 o.corrector.maximum_newton_steps=40;
 auto ref=solve_radiative_steady_heat_2d(f.target.p,f.target.law,f.initial,o.corrector);
 TOXAL_REQUIRE(ref.status==RadiativeSteadyHeat2DStatus::Converged);
 for(size_t i=0;i<ref.temperature_K.size();++i)TOXAL_REQUIRE_NEAR(sec.last_accepted_solution->temperature_K[i],ref.temperature_K[i],2e-6);
}
TOXAL_TEST(radiative_continuation_transactional_failure_and_defect_policy){
 auto f=path(8,4,2);auto o=controls();auto r=run(f,o);
 TOXAL_REQUIRE(r.status==RadiativeContinuationStatus2D::TargetReached);
 bool rejected=false;for(auto a:r.attempts)if(a.decision==RadiativeContinuationDecision2D::PredictionDefectRejected){
   rejected=true;TOXAL_REQUIRE(a.solver_status==RadiativeSteadyHeat2DStatus::Converged&&*a.corrected_prediction_defect_K>*a.prediction_limit_K);
 }
 TOXAL_REQUIRE(rejected);
 auto budget=o;budget.maximum_native_attempts=1;
 auto b=run(f,budget);TOXAL_REQUIRE(b.status==RadiativeContinuationStatus2D::AttemptBudget&&b.last_accepted_lambda==0.&&b.accepted.size()==1);
 budget.retain_accepted_temperatures=false;budget.maximum_retained_temperature_values=0;
 auto compact=run(f,budget);TOXAL_REQUIRE(compact.accepted.front().temperature_K.empty()&&!compact.last_accepted_solution->temperature_K.empty());
 auto wrong=f;wrong.spatial.source_W_m3=f.end.source_W_m3;
 TOXAL_REQUIRE(rejects([&]{(void)run(wrong,o);}));
 wrong=f;wrong.spatial.boundary[0].value=[](double,double){return 300.;};
 TOXAL_REQUIRE(rejects([&]{(void)run(wrong,o);}));
 wrong=f;wrong.end.nonlinear_sides[1].reset();
 TOXAL_REQUIRE(rejects([&]{(void)run(wrong,o);}));
 auto bad=path(8,4,3);auto limit=o;limit.minimum_step=.5;limit.initial_step=.5;
 auto l=run(bad,limit);TOXAL_REQUIRE(l.status==RadiativeContinuationStatus2D::StepResolutionLimit&&l.last_accepted_lambda==0.&&l.accepted.size()==1);
 auto start=bad;std::fill(start.initial.begin(),start.initial.end(),350.);
 auto no=o;no.corrector.maximum_newton_steps=0;
 auto s=run(start,no);TOXAL_REQUIRE(s.status==RadiativeContinuationStatus2D::StartFailure&&!s.last_accepted_solution&&!s.last_accepted_lambda);
 auto range=range_path();auto bounded=o;bounded.corrector.maximum_temperature_K=330.;bounded.minimum_step=.001;
 auto t=run(range,bounded);TOXAL_REQUIRE(t.status!=RadiativeContinuationStatus2D::TargetReached&&t.last_accepted_lambda&&*t.last_accepted_lambda<1.);
 TOXAL_REQUIRE(t.last_accepted_solution->temperature_K==t.accepted.back().temperature_K);
 auto cap=o;cap.maximum_retained_temperature_values=4;TOXAL_REQUIRE(rejects([&]{(void)run(f,cap);}));
 auto invalid=f;invalid.end.nonlinear_sides[1]->emissivity=std::numeric_limits<double>::quiet_NaN();
 TOXAL_REQUIRE(rejects([&]{(void)run(invalid,o);}));
}
TOXAL_TEST(radiative_continuation_warm_fallback_after_secant_direct_failure){
 auto f=path(8,4,2);auto o=controls();o.corrector.maximum_newton_steps=1;
 o.initial_step=.125;o.maximum_step=1.;o.growth_factor=4.;o.absolute_predictor_tolerance_K=100.;
 auto r=run(f,o);TOXAL_REQUIRE(r.status==RadiativeContinuationStatus2D::TargetReached);
 unsigned fall=0;
 for(size_t i=1;i<r.attempts.size();++i)if(r.attempts[i].predictor==RadiativeContinuationPredictor2D::WarmFallback){
   ++fall;const auto& p=r.attempts[i-1];TOXAL_REQUIRE(p.predictor==RadiativeContinuationPredictor2D::Secant&&p.decision==RadiativeContinuationDecision2D::DirectFailure&&p.lambda==r.attempts[i].lambda);
 }
 TOXAL_REQUIRE(fall>0);
}
