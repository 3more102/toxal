#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_interval_schedule.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(interval_schedule_scalar_mass_and_source){
 IntervalImplicitGraphStep a{{{1,2}},{{1,1}},{{{0,0},{0,0},{0,0}}},{}};
 auto r=propagate_interval_implicit_schedule(std::vector<IntervalImplicitGraphStep>{a,a},std::vector<double>{1},std::vector<double>{1});
 TOXAL_REQUIRE(r.status==IntervalScheduleStatus::Certified&&r.completed_steps==2&&r.lower[0]<=2&&r.upper[0]>=3);
 TOXAL_REQUIRE(r.lower[0]>1.999999&&r.upper[0]<3.000001&&!r.steps[0].proof.empty());
}
TOXAL_TEST(interval_schedule_exact_hidden_mass_endpoint){
 IntervalImplicitGraphStep a{{{0x1p-100,0x1p-100}},{{1,1}},{{{1,1},{0,0},{0,0}}},{}};
 auto st=verify_interval_implicit_step(a,std::vector<double>{2},std::vector<double>{2},std::vector<double>{0},std::vector<double>{1});
 TOXAL_REQUIRE(st==IntervalScheduleStatus::WitnessRejected);
 a.mass_rate={{1,2}};a.source={{0,0}};a.sinks={{{0,0},{0,0},{0,0}}};
 st=verify_interval_implicit_step(a,std::vector<double>{1},std::vector<double>{2},std::vector<double>{1},std::vector<double>{2});
 TOXAL_REQUIRE(st==IntervalScheduleStatus::Certified);
}
TOXAL_TEST(interval_schedule_optional_edges_and_signed_hinge){
 IntervalImplicitGraphStep a{{{1,2},{2,3}},{{-2,1},{1,3}},{{{0,1},{1,2},{1,2}},{{0,1},{1,4},{0,1}}},{{0,1,{0,1}}}};
 auto r=propagate_interval_implicit_schedule(std::vector<IntervalImplicitGraphStep>{a},std::vector<double>{-1,0},std::vector<double>{1,2});
 TOXAL_REQUIRE(r.status==IntervalScheduleStatus::Certified&&r.steps.size()==1);
 TOXAL_REQUIRE(verify_interval_implicit_step(a,std::vector<double>{-1,0},std::vector<double>{1,2},r.lower,r.upper)==IntervalScheduleStatus::Certified);
}
TOXAL_TEST(interval_schedule_budget_partial_tightening_and_full_withholding){
 IntervalImplicitGraphStep a{{{1,2}},{{1,1}},{{{0,0},{0,0},{0,0}}},{}};IntervalScheduleOptions o;o.maximum_row_checks=0;
 auto r=propagate_interval_implicit_schedule(std::vector<IntervalImplicitGraphStep>{a,a},std::vector<double>{1},std::vector<double>{1},o);
 TOXAL_REQUIRE(r.status==IntervalScheduleStatus::Certified&&r.tightening_limited&&r.completed_steps==2&&r.cuts==0);
 o.maximum_verification_work=1;r=propagate_interval_implicit_schedule(std::vector<IntervalImplicitGraphStep>{a,a},std::vector<double>{1},std::vector<double>{1},o);
 TOXAL_REQUIRE(r.status==IntervalScheduleStatus::WorkBudget&&r.steps.empty()&&r.lower.empty());
}
TOXAL_TEST(interval_schedule_positive_mass_required){
 IntervalImplicitGraphStep a{{{0,1}},{{1,1}},{{{0,0},{0,0},{0,0}}},{}};bool bad=false;
 try{(void)propagate_interval_implicit_schedule(std::vector<IntervalImplicitGraphStep>{a},std::vector<double>{1},std::vector<double>{1});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
}
