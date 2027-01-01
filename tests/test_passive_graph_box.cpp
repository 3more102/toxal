#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_box.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(graph_box_scalar_signed_exact){
 auto r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{2,4}},{},std::vector<GraphBoxInterval>{{-6,8}},std::vector<double>{-3},std::vector<double>{4});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::Certified&&r.lower[0]==-3&&r.upper[0]==4);
 r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{2,4}},{},std::vector<GraphBoxInterval>{{-6,8}},std::vector<double>{-2},std::vector<double>{4});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::WitnessRejected&&r.lower.empty());
}
TOXAL_TEST(graph_box_exact_hidden_negative_residual){
 auto r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{1,1},{1,1}},std::vector<GraphBoxLink>{{0,1,{0x1p-100,0x1p-100}}},std::vector<GraphBoxInterval>{{1,1},{0,0}},std::vector<double>{0,0},std::vector<double>{1,2});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::WitnessRejected&&r.failing_row==0&&r.upper.empty());
}
TOXAL_TEST(graph_box_zero_optional_link_and_grounding){
 std::vector<GraphBoxLink>e{{0,1,{0,1}}};std::vector<GraphBoxInterval>q{{0,1},{0,1}};
 auto r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{1,2},{0,2}},e,q,std::vector<double>{0,0},std::vector<double>{1,1});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::Ungrounded);
 r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{1,2},{1,2}},e,q,std::vector<double>{0,0},std::vector<double>{1,1});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::Certified);
}
TOXAL_TEST(graph_box_constructor_signed_and_uniform_scaling){
 for(double k:{1e-100,1.,1e100}){
  std::vector<GraphBoxInterval>s{{2*k,3*k},{k,2*k}},q{{-2*k,3*k},{-k,4*k}};
  std::vector<GraphBoxLink>e{{0,1,{k,1.25*k}}};
  auto r=enclose_passive_graph_box(s,e,q);
  TOXAL_REQUIRE(r.status==GraphBoxStatus::Certified&&r.lower.size()==2&&r.attempts>0);
  TOXAL_REQUIRE(verify_passive_graph_box(s,e,q,r.lower,r.upper).status==GraphBoxStatus::Certified);
 }
}
TOXAL_TEST(graph_box_heuristic_abstention_and_budget){
 std::vector<GraphBoxInterval>s{{1,1},{0,0}},q{{1,1},{1,1}};
 std::vector<GraphBoxLink>e{{0,1,{1,100}}};
 auto r=enclose_passive_graph_box(s,e,q);
 TOXAL_REQUIRE(r.status==GraphBoxStatus::BarrierUnavailable&&r.upper.empty());
 // A different witness establishes existence; failed search was not impossibility.
 r=verify_passive_graph_box(s,e,q,std::vector<double>{0,0},std::vector<double>{101,102});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::Certified);
 r=verify_passive_graph_box(s,e,q,std::vector<double>{0,0},std::vector<double>{101,102},1);
 TOXAL_REQUIRE(r.status==GraphBoxStatus::WorkBudget&&r.upper.empty());
 GraphBoxOptions o;o.maximum_attempts=0;r=enclose_passive_graph_box(s,e,q,o);
 TOXAL_REQUIRE(r.status==GraphBoxStatus::WorkBudget);
}
TOXAL_TEST(graph_box_exact_huge_products_no_overflow){
 auto r=verify_passive_graph_box(std::vector<GraphBoxInterval>{{1e308,1e308},{1e308,1e308}},std::vector<GraphBoxLink>{{0,1,{1e308,1e308}}},std::vector<GraphBoxInterval>{{0,0},{0,0}},std::vector<double>{-1e308,-1e308},std::vector<double>{1e308,1e308});
 TOXAL_REQUIRE(r.status==GraphBoxStatus::Certified);
}
