#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_gradient_box.hpp"
#include <cmath>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(gradient_box_scalar_exact){
 auto r=certify_passive_graph_gradient_box(std::vector<GraphBoxInterval>{{2,2}},{},std::vector<GraphBoxInterval>{{4,4}},std::vector<double>{6},std::vector<double>{2},std::vector<double>{2},std::vector<double>{3},std::vector<double>{3});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::Certified&&r.sink_derivative[0].low==-6&&r.sink_derivative[0].high==-6&&r.objective.low==12&&r.objective.high==12&&r.source_derivative[0].low==3);
}
TOXAL_TEST(gradient_box_scalar_interval_contains_exact_extremes){
 auto r=enclose_passive_graph_gradient_box(std::vector<GraphBoxInterval>{{1,2}},{},std::vector<GraphBoxInterval>{{2,4}},std::vector<double>{3});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::Certified&&r.sink_derivative[0].low<=-12&&r.sink_derivative[0].high>=-1.5);
 TOXAL_REQUIRE(r.objective.low<=3&&r.objective.high>=12&&r.source_derivative[0].low<=1.5&&r.source_derivative[0].high>=3);
 TOXAL_REQUIRE(r.sink_derivative[0].high-r.sink_derivative[0].low<10.500001);
}
TOXAL_TEST(gradient_box_exact_subnormal_and_overflow){
 double v=0x1p-600,t=std::numeric_limits<double>::denorm_min();
 auto r=certify_passive_graph_gradient_box(std::vector<GraphBoxInterval>{{1,1}},{},std::vector<GraphBoxInterval>{{v,v}},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::Certified&&r.sink_derivative[0].low==-t&&r.sink_derivative[0].high==0&&r.objective.low==0&&r.objective.high==t);
 v=1e200;r=certify_passive_graph_gradient_box(std::vector<GraphBoxInterval>{{1,1}},{},std::vector<GraphBoxInterval>{{v,v}},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v},std::vector<double>{v});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::ArithmeticRange&&r.sink_derivative.empty());
}
TOXAL_TEST(gradient_box_invalid_witness_and_budget){
 std::vector<GraphBoxInterval>s{{1,1}},q{{2,2}};std::vector<double>c{3};
 auto r=certify_passive_graph_gradient_box(s,{},q,c,std::vector<double>{1},std::vector<double>{1},c,c);
 TOXAL_REQUIRE(r.status==GradientBoxStatus::PrimalUnavailable&&r.sink_derivative.empty());
 r=certify_passive_graph_gradient_box(s,{},q,c,std::vector<double>{2},std::vector<double>{2},std::vector<double>{1},std::vector<double>{1});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::DualUnavailable&&r.sink_derivative.empty());
 r=certify_passive_graph_gradient_box(s,{},q,c,std::vector<double>{2},std::vector<double>{2},c,c,1);
 TOXAL_REQUIRE(r.status==GradientBoxStatus::WorkBudget&&r.sink_derivative.empty());
}
TOXAL_TEST(gradient_box_parallel_edges_same_derivative){
 std::vector<GraphBoxInterval>s{{1,1},{1,1}},q{{1,2},{3,4}};std::vector<GraphBoxLink>e{{0,1,{1,2}},{1,0,{1,2}}};
 auto r=enclose_passive_graph_gradient_box(s,e,q,std::vector<double>{1,-1});
 TOXAL_REQUIRE(r.status==GradientBoxStatus::Certified);
 TOXAL_REQUIRE(r.edge_derivative[0].low==r.edge_derivative[1].low&&r.edge_derivative[0].high==r.edge_derivative[1].high);
}
