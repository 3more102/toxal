#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_nonlinear_box.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(nonlinear_box_scalar_threshold_extrema){
 std::vector<ThresholdSinkBox>s{{{1,2},{2,4},{1,2}}};std::vector<GraphBoxInterval>q{{3,8}};
 auto r=enclose_nonlinear_graph_box(s,{},q);
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Certified&&r.lower[0]<=7./6&&r.upper[0]>=4&&r.maximum_width<2.84);
 q={{-6,-2}};r=enclose_nonlinear_graph_box(s,{},q);
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Certified&&r.lower[0]<=-6&&r.upper[0]>=-1&&r.maximum_width<5.000001);
}
TOXAL_TEST(nonlinear_box_exact_hidden_hinge){
 auto r=verify_nonlinear_graph_box(std::vector<ThresholdSinkBox>{{{1,1},{0x1p-100,0x1p-100},{0,0}}},{},
   std::vector<GraphBoxInterval>{{1,1}},std::vector<double>{1},std::vector<double>{2});
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::WitnessRejected&&r.lower.empty());
}
TOXAL_TEST(nonlinear_box_grounding_and_optional_edge){
 std::vector<ThresholdSinkBox>s{{{1,2},{1,2},{0,1}},{{0,1},{1,2},{0,1}}};
 std::vector<GraphBoxLink>e{{0,1,{0,1}}};std::vector<GraphBoxInterval>q{{0,1},{0,1}};
 auto r=enclose_nonlinear_graph_box(s,e,q);TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Ungrounded&&r.lower.empty());
 s[1].baseline={1,2};r=verify_nonlinear_graph_box(s,e,q,std::vector<double>{0,0},std::vector<double>{1,1});
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Certified);
}
TOXAL_TEST(nonlinear_box_barrier_abstains_with_direct_witness){
 std::vector<ThresholdSinkBox>s{{{1,1},{0,0},{0,0}},{{0,0},{0,0},{0,0}}};
 std::vector<GraphBoxLink>e{{0,1,{1,100}}};std::vector<GraphBoxInterval>q{{1,1},{1,1}};
 auto r=enclose_nonlinear_graph_box(s,e,q);
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::BarrierUnavailable&&r.upper.empty());
 r=verify_nonlinear_graph_box(s,e,q,std::vector<double>{0,0},std::vector<double>{101,102});
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Certified);
}
TOXAL_TEST(nonlinear_box_budget_and_huge_exact_terms){
 NonlinearBoxOptions o;o.maximum_total_factor_work=1;
 auto r=enclose_nonlinear_graph_box(std::vector<ThresholdSinkBox>{{{1,2},{1,2},{0,1}}},{},std::vector<GraphBoxInterval>{{1,2}},o);
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::WorkBudget&&r.upper.empty());
 r=verify_nonlinear_graph_box(std::vector<ThresholdSinkBox>{{{1e308,1e308},{1e308,1e308},{0,1e307}}},{},
   std::vector<GraphBoxInterval>{{0,0}},std::vector<double>{-1e308},std::vector<double>{1e308});
 TOXAL_REQUIRE(r.status==NonlinearBoxStatus::Certified);
}
