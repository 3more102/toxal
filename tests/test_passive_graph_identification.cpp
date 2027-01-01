#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_identification.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(graph_id_two_experiments){
 std::vector<GraphSteadyObservation>o{{{1,2},{1,12}},{{3,-1},{20,-13}}};
 auto r=identify_passive_graph(2,std::vector<IdentificationEdge>{{0,1}},std::vector<std::size_t>{0,1},o);
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::ResidualRejected);
 // g=2, s0=3, s1=5: second q0=17, q1=-13; first q1=12.
 // use consistent second load
 o[1].source[0]=17;r=identify_passive_graph(2,std::vector<IdentificationEdge>{{0,1}},std::vector<std::size_t>{0,1},o);
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::Available&&r.modular_rank==3&&r.numerical_rank==3);
 TOXAL_REQUIRE(std::abs(r.edge_conductance[0]-2)<1e-12&&std::abs(r.sink_conductance[0]-3)<1e-12&&std::abs(r.sink_conductance[1]-5)<1e-12);
}
TOXAL_TEST(graph_id_modular_prime_fallback_and_abstention){
 auto r=identify_passive_graph(1,{},std::vector<std::size_t>{0},std::vector<GraphSteadyObservation>{{{2147483647.},{4294967294.}}});
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::Available&&r.rank_witness_prime==1000000007U&&r.sink_conductance[0]==2);
 r=identify_passive_graph(2,{},std::vector<std::size_t>{0,1},std::vector<GraphSteadyObservation>{{{2147483647.,1000000007.},{2147483647.,1000000007.}}});
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::RankUnproven&&r.modular_rank==1&&r.sink_conductance.empty());
}
TOXAL_TEST(graph_id_duplicate_edges_and_near_dependent){
 std::vector<GraphSteadyObservation>o{{{1,2},{1,12}},{{3,-1},{17,-13}}};
 auto r=identify_passive_graph(2,std::vector<IdentificationEdge>{{0,1},{1,0}},std::vector<std::size_t>{0,1},o);
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::RankUnproven&&r.modular_rank<4);
 o={{{1,2},{1,12}},{{1,2+0x1p-45},{1-0x1p-44,12+7*0x1p-45}}};
 r=identify_passive_graph(2,std::vector<IdentificationEdge>{{0,1}},std::vector<std::size_t>{0,1},o);
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::NumericallyIllConditioned&&r.modular_rank==3&&r.sink_conductance.empty());
}
TOXAL_TEST(graph_id_signed_or_inconsistent_loads_withheld){
 auto r=identify_passive_graph(1,{},std::vector<std::size_t>{0},std::vector<GraphSteadyObservation>{{{1},{-1}}});
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::Nonpassive&&r.sink_conductance.empty());
 r=identify_passive_graph(1,{},std::vector<std::size_t>{0},std::vector<GraphSteadyObservation>{{{1},{1}},{{1},{2}}});
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::ResidualRejected&&r.sink_conductance.empty());
}
TOXAL_TEST(graph_id_tiny_dyadic_values_and_budgets){
 auto r=identify_passive_graph(1,{},std::vector<std::size_t>{0},std::vector<GraphSteadyObservation>{{{0x1p-1074},{0x1p-1073}}});
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::Available&&r.sink_conductance[0]==2);
 GraphIdentificationOptions o;o.maximum_work=1;r=identify_passive_graph(1,{},std::vector<std::size_t>{0},std::vector<GraphSteadyObservation>{{{1},{1}}},o);
 TOXAL_REQUIRE(r.status==GraphIdentificationStatus::WorkBudget&&r.sink_conductance.empty());
}
