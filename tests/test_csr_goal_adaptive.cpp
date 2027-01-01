#include "test_framework.hpp"
#include "toxal/linalg/csr_goal_adaptive.hpp"
#include <array>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(adaptive_goal_meets_from_exact_dual_without_primal_convergence){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,4}});
 std::array<double,2>b{2,8},c{2,-4},x{0,0},z{1,-1};
 auto r=solve_adaptive_csr_goal(A,b,c,{}, {},x,z);
 TOXAL_REQUIRE(r.enclosure_available&&r.status==AdaptiveGoalStatus::GoalMet);
 TOXAL_REQUIRE(r.inner_iterations==0&&r.steps.empty()&&r.lower<=-6&&r.upper>=-6);
 TOXAL_REQUIRE(r.primal[0]==0&&r.primal[1]==0);
}
TOXAL_TEST(adaptive_goal_native_correction_monotone_and_bounded){
 auto A=CsrMatrix::from_triplets(3,3,{{0,0,4},{0,1,-1},{1,0,-1},{1,1,4},{1,2,-1},{2,1,-1},{2,2,4}});
 std::array<double,3>b{3,2,3},c{4,0,-4};
 AdaptiveGoalOptions o;o.maximum_inner_iterations=1;o.total_iteration_budget=19;
 const auto r=solve_adaptive_csr_goal(A,b,c,o);
 TOXAL_REQUIRE(r.enclosure_available&&r.lower<=0&&r.upper>=0&&r.inner_iterations<=19);
 TOXAL_REQUIRE(!r.steps.empty()&&r.steps[0].accepted!=GoalCorrection::None);
 std::size_t steps=0,evals=1;
 for(auto s:r.steps){
  steps+=s.primal_iterations+s.dual_iterations;evals+=s.candidate_evaluations;
  TOXAL_REQUIRE(s.primal_iterations<=1&&s.dual_iterations<=1);
  TOXAL_REQUIRE(s.lower<=0&&s.upper>=0&&s.width_upper<=s.previous_width_upper);
  if(s.accepted!=GoalCorrection::None)TOXAL_REQUIRE(s.width_upper<s.previous_width_upper);
 }
 TOXAL_REQUIRE(steps==r.inner_iterations&&evals==r.certificate_evaluations);
}
TOXAL_TEST(adaptive_goal_budget_preserves_initial_enclosure){
 auto A=CsrMatrix::from_triplets(1,1,{{0,0,2}});
 std::array<double,1>b{4},c{6},x{};
 AdaptiveGoalOptions o;o.total_iteration_budget=0;o.absolute_width_tolerance=0;
 auto init=certify_csr_goal(A,b,c,x,x);
 auto r=solve_adaptive_csr_goal(A,b,c,o);
 TOXAL_REQUIRE(r.status==AdaptiveGoalStatus::IterationBudget&&r.enclosure_available);
 TOXAL_REQUIRE(r.lower==init.lower&&r.upper==init.upper&&r.inner_iterations==0&&r.certificate_evaluations==1);
 o.total_iteration_budget=1;
 auto one=solve_adaptive_csr_goal(A,b,c,o);
 TOXAL_REQUIRE(one.inner_iterations<=1&&one.enclosure_available&&one.lower<=12&&one.upper>=12);
}
TOXAL_TEST(adaptive_goal_unverified_and_invalid_options){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,1}});
 std::array<double,2>b{1,1};
 auto r=solve_adaptive_csr_goal(A,b,b);
 TOXAL_REQUIRE(!r.enclosure_available&&r.status==AdaptiveGoalStatus::CertificateUnavailable&&r.inner_iterations==0);
 AdaptiveGoalOptions o;o.maximum_backtracks=13;
 bool rejected=false;try{(void)solve_adaptive_csr_goal(A,b,b,o);}catch(const std::invalid_argument&){rejected=true;}
 TOXAL_REQUIRE(rejected);
}
TOXAL_TEST(adaptive_goal_unattainable_zero_width_is_not_promoted){
 auto A=CsrMatrix::from_triplets(1,1,{{0,0,3}});
 std::array<double,1>b{1};
 AdaptiveGoalOptions o;o.absolute_width_tolerance=0;
 const auto r=solve_adaptive_csr_goal(A,b,b,o);
 TOXAL_REQUIRE(r.enclosure_available&&r.status!=AdaptiveGoalStatus::GoalMet);
 TOXAL_REQUIRE(r.lower<=1./3&&r.upper>=1./3&&r.width_upper>0);
}
TOXAL_TEST(adaptive_goal_weighted_coercivity_narrowing){
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,2},{1,0,2},{1,1,9}});
 std::array<double,2>b{3,11},c{1,1},w{3,1};
 const auto r=solve_adaptive_csr_goal(A,b,c,{},w);
 TOXAL_REQUIRE(r.enclosure_available&&r.status==AdaptiveGoalStatus::GoalMet&&r.lower<=2&&r.upper>=2);
 TOXAL_REQUIRE(r.inner_iterations>0);
}
