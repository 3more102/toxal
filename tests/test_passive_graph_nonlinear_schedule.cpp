#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_nonlinear_schedule.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(nonlinear_schedule_scalar_activation_and_dissipation){
 NonlinearImplicitStep a{{2},{0},{{1,3,1}},{}};
 auto r=propagate_nonlinear_implicit_schedule(std::vector<NonlinearImplicitStep>{a,a,a},std::vector<double>{4});
 TOXAL_REQUIRE(r.status==NonlinearScheduleStatus::Certified&&r.completed_steps==3);
 double x=4;for(const auto& s:r.steps){
  x=2*x<=3?2*x/3:(2*x+3)/6;
  TOXAL_REQUIRE(s.lower[0]<=x&&s.upper[0]>=x&&s.quadratic_after<=s.quadratic_before&&std::abs(s.balance_defect)<1e-10);
 }
}
TOXAL_TEST(nonlinear_schedule_variable_mass_and_source){
 NonlinearImplicitStep a{{1,2},{3,-2},{{1,0,0},{0,0,0}},{}},b{{2,4},{0,0},{{0,0,0},{0,0,0}},{}};
 auto r=propagate_nonlinear_implicit_schedule(std::vector<NonlinearImplicitStep>{a,b},std::vector<double>{1,2});
 TOXAL_REQUIRE(r.status==NonlinearScheduleStatus::Certified&&r.lower==std::vector<double>({2,1})&&r.upper==r.lower);
}
TOXAL_TEST(nonlinear_schedule_original_equation_exact_hidden_hinge){
 NonlinearImplicitStep a{{1},{1},{{1,0x1p-100,0}},{}};
 auto r=verify_nonlinear_implicit_step(a,std::vector<double>{1},std::vector<double>{1},std::vector<double>{1},std::vector<double>{2});
 TOXAL_REQUIRE(r==NonlinearScheduleStatus::WitnessRejected);
 // Upper previous state matters, even though a single lower-state solve is feasible.
 a={{1},{0},{{0,0,0}},{}};
 TOXAL_REQUIRE(verify_nonlinear_implicit_step(a,std::vector<double>{1},std::vector<double>{2},std::vector<double>{1},std::vector<double>{1})==NonlinearScheduleStatus::WitnessRejected);
}
TOXAL_TEST(nonlinear_schedule_work_and_step_limits_no_partial){
 NonlinearImplicitStep a{{2},{0},{{1,3,1}},{}};NonlinearScheduleOptions o;o.maximum_steps=1;
 auto r=propagate_nonlinear_implicit_schedule(std::vector<NonlinearImplicitStep>{a,a},std::vector<double>{4},o);
 TOXAL_REQUIRE(r.status==NonlinearScheduleStatus::StepBudget&&r.steps.empty());
 o.maximum_steps=2;o.maximum_outer_verification_work=1;
 r=propagate_nonlinear_implicit_schedule(std::vector<NonlinearImplicitStep>{a,a},std::vector<double>{4},o);
 TOXAL_REQUIRE(r.status==NonlinearScheduleStatus::WorkBudget&&r.lower.empty()&&r.steps.empty());
}
TOXAL_TEST(nonlinear_schedule_huge_exact_products_without_rounded_equation){
 NonlinearImplicitStep a{{1e308},{0},{{0,0,0}},{}};
 TOXAL_REQUIRE(verify_nonlinear_implicit_step(a,std::vector<double>{1e308},std::vector<double>{1e308},std::vector<double>{1e308},std::vector<double>{1e308})==NonlinearScheduleStatus::Certified);
}
