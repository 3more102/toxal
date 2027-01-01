#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_nonlinear.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(nonlinear_graph_scalar_regimes){
 for(double q:{-2.,0.,2.,3.,9.}){
  auto r=solve_nonlinear_passive_graph(std::vector<ThresholdSink>{{2,3,1}},{},std::vector<double>{q});
  auto exact=q<=2?q/2:(q+3)/5;
  TOXAL_REQUIRE(r.status==NonlinearGraphStatus::Certified&&r.lower[0]<=exact&&r.upper[0]>=exact&&std::abs(r.field[0]-exact)<1e-13);
 }
}
TOXAL_TEST(nonlinear_graph_threshold_deactivation){
 // Baseline field [26/3,19/3], both initially active. Strong extraction at node 0
 // deactivates weak node 1; final root [2,3].
 std::vector<ThresholdSink>s{{1,10,1},{1,.5,4}};std::vector<PassiveGraphLink>e{{0,1,1}};
 // F([2,3]) = [11,4]
 auto r=solve_nonlinear_passive_graph(s,e,std::vector<double>{11,4});
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::Certified&&r.activated_nodes==1&&r.iterations>=2);
 TOXAL_REQUIRE(r.lower[0]<=2&&r.upper[0]>=2&&r.lower[1]<=3&&r.upper[1]>=3);
}
TOXAL_TEST(nonlinear_graph_exact_hidden_and_large_signs){
 auto r=verify_nonlinear_passive_graph(std::vector<ThresholdSink>{{1,0,0},{1,0,0}},std::vector<PassiveGraphLink>{{0,1,0x1p-100}},std::vector<double>{1,0},std::vector<double>{0,0},std::vector<double>{1,2});
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::WitnessRejected&&r.upper.empty());
 r=verify_nonlinear_passive_graph(std::vector<ThresholdSink>{{1e308,1e308,1e307}},{},std::vector<double>{0},std::vector<double>{-1e308},std::vector<double>{1e308});
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::Certified);
}
TOXAL_TEST(nonlinear_graph_grounding_and_budgets){
 auto r=solve_nonlinear_passive_graph(std::vector<ThresholdSink>{{0,1,0}},{},std::vector<double>{1});
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::Ungrounded&&r.field.empty());
 NonlinearGraphOptions o;o.maximum_total_factor_work=1;
 r=solve_nonlinear_passive_graph(std::vector<ThresholdSink>{{1,2,1}},{},std::vector<double>{3},o);
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::WorkBudget&&r.lower.empty());
 o.maximum_total_factor_work=1000;o.maximum_iterations=1;
 r=solve_nonlinear_passive_graph(std::vector<ThresholdSink>{{1,10,1},{1,.5,4}},std::vector<PassiveGraphLink>{{0,1,1}},std::vector<double>{11,4},o);
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::IterationLimit&&r.field.empty());
}
TOXAL_TEST(nonlinear_graph_wide_certified_not_target){
 NonlinearGraphOptions o;o.relative_width_tolerance=0;
 auto r=solve_nonlinear_passive_graph(std::vector<ThresholdSink>{{3,0,0}},{},std::vector<double>{1},o);
 TOXAL_REQUIRE(r.status==NonlinearGraphStatus::WideCertified&&r.lower[0]<=1./3&&r.upper[0]>=1./3);
}
