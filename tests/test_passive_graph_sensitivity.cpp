#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_sensitivity.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(graph_sensitivity_single_node_exact){
 auto r=passive_graph_sensitivity(std::vector<double>{2},{},std::vector<double>{6},std::vector<double>{4});
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Available&&r.primal==std::vector<double>{3}&&r.adjoint==std::vector<double>{2});
 TOXAL_REQUIRE(r.functional==12&&r.sink_derivative==std::vector<double>{-6}&&r.source_derivative==std::vector<double>{2});
}
TOXAL_TEST(graph_sensitivity_two_node_exact_signed){
 // L=[3,-2;-2,2], x=[1,3], lambda=[2,-1]
 auto r=passive_graph_sensitivity(std::vector<double>{1,0},std::vector<PassiveGraphLink>{{0,1,2}},std::vector<double>{-3,4},std::vector<double>{8,-6});
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Available);
 TOXAL_REQUIRE(r.primal==std::vector<double>({1,3})&&r.adjoint==std::vector<double>({2,-1}));
 TOXAL_REQUIRE(r.functional==-10&&r.edge_derivative[0]==6&&r.sink_derivative==std::vector<double>({-2,3}));
}
TOXAL_TEST(graph_sensitivity_parallel_edges_and_reciprocity){
 std::vector<double>s{1,0,3},q{1,-2,3},c{-3,2,1};
 std::vector<PassiveGraphLink>e{{0,1,2},{1,0,1},{1,2,.5}};
 auto r=passive_graph_sensitivity(s,e,q,c),v=passive_graph_sensitivity(s,e,c,q);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Available&&v.status==GraphSensitivityStatus::Available);
 TOXAL_REQUIRE(r.edge_derivative[0]==r.edge_derivative[1]);
 TOXAL_REQUIRE(r.primal==v.adjoint&&r.adjoint==v.primal&&r.edge_derivative==v.edge_derivative&&r.sink_derivative==v.sink_derivative);
 TOXAL_REQUIRE(std::abs(r.functional-v.functional)<1e-14);
}
TOXAL_TEST(graph_sensitivity_common_scaling_and_euler_identity){
 for(double b:{1e-80,1.,1e80}){
 std::vector<double>s{2*b,0},q{4*b,3*b},c{1,-2};std::vector<PassiveGraphLink> e{{0,1,2*b}};
 auto r=passive_graph_sensitivity(s,e,q,c);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Available);
 TOXAL_REQUIRE(std::abs(r.primal[0]-3.5)<1e-14&&std::abs(r.primal[1]-5)<1e-14);
 TOXAL_REQUIRE(std::abs(r.sink_derivative[0]*s[0]+r.edge_derivative[0]*e[0].conductance+r.functional)<1e-13);
 }
}
TOXAL_TEST(graph_sensitivity_withholding_controls){
 std::vector<double>s{3,0},q{1,0},c{1,0};std::vector<PassiveGraphLink>e{{0,1,2}};
 GraphSensitivityOptions o;o.maximum_total_work=1;
 auto r=passive_graph_sensitivity(s,e,q,c,o);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::WorkBudget&&r.primal.empty());
 o.maximum_total_work=100000;o.relative_residual_tolerance=0;
 r=passive_graph_sensitivity(s,e,q,c,o);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::ResidualScreen&&r.primal.empty()&&r.edge_derivative.empty()&&r.primal_relative_residual>0);
 r=passive_graph_sensitivity(std::vector<double>{0,0},e,q,c);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Ungrounded&&r.source_derivative.empty());
 r=passive_graph_sensitivity(std::vector<double>{1e-200},{},std::vector<double>{1},std::vector<double>{1});
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Unrepresentable&&r.primal.empty());
}
TOXAL_TEST(graph_sensitivity_invalid_input){
 bool bad=false;try{(void)passive_graph_sensitivity(std::vector<double>{1},{},std::vector<double>{1},{});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
}
