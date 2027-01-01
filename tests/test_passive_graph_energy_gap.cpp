#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_energy_gap.hpp"
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
using namespace toxal::linalg;
TOXAL_TEST(graph_energy_gap_scalar_and_large_common_offset){
 const std::array<ThresholdSink,1>s{{{1,0,0}}};
 auto r=certify_passive_graph_energy_gap(s,{},std::array<double,1>{1},std::array<double,1>{2},{});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified&&r.gap_upper>=.5&&r.gap_upper<.500000000001);
 const double q=0x1p40,x=q+1;
 r=certify_passive_graph_energy_gap(s,{},std::array<double,1>{q},std::array<double,1>{x},{});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified&&r.gap_upper>=.5&&r.gap_upper<.500000000001);
 const double naive=(.5*x*x-q*x)-(.5*q*q-q*q);
 TOXAL_REQUIRE(naive==0); // ordinary subtraction loses the exact half-unit gap
}
TOXAL_TEST(graph_energy_gap_threshold_crossing_bregman){
 const std::array<ThresholdSink,1>s{{{1,2,1}}};
 auto r=propose_passive_graph_energy_gap(s,{},std::array<double,1>{7},std::array<double,1>{-1});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified&&r.gap_upper>=20&&r.gap_upper<20.000000001);
}
TOXAL_TEST(graph_energy_gap_balanced_sinkless_node_and_bad_witness){
 const std::array<ThresholdSink,2>s{{{1,0,0},{0,0,0}}};
 const std::array<PassiveGraphLink,1>e{{{0,1,1}}};
 const std::array<double,2>q{1,-1},x{1,0};
 auto r=certify_passive_graph_energy_gap(s,e,q,x,std::array<double,1>{1});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified&&r.gap_upper>=.5&&r.gap_upper<.500000001);
 TOXAL_REQUIRE(r.dual_sink_lower[1]==0&&r.dual_sink_upper[1]==0);
 r=certify_passive_graph_energy_gap(s,e,q,x,std::array<double,1>{.5});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::DualDomainUnavailable&&r.node_gap_upper.empty());
}
TOXAL_TEST(graph_energy_gap_hinge_only_and_domain){
 const std::array<ThresholdSink,1>s{{{0,2,1}}};
 auto r=propose_passive_graph_energy_gap(s,{},std::array<double,1>{0},std::array<double,1>{-3});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified&&r.gap_upper==0);
 r=propose_passive_graph_energy_gap(s,{},std::array<double,1>{-1},std::array<double,1>{-3});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::DualDomainUnavailable);
}
TOXAL_TEST(graph_energy_gap_zero_edge_and_explicit_budget){
 const std::array<ThresholdSink,2>s{{{1,0,0},{1,0,0}}};
 const std::array<PassiveGraphLink,1>e{{{0,1,0}}};const std::array<double,2>q{1,2},x{1,2};
 auto r=certify_passive_graph_energy_gap(s,e,q,x,std::array<double,1>{1});
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::DualDomainUnavailable);
 GraphEnergyGapOptions o;o.maximum_edges=0;
 r=propose_passive_graph_energy_gap(s,e,q,x,o);
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::WorkBudget&&r.edge_flux.empty());
}
TOXAL_TEST(graph_energy_gap_exponent_scaling_and_rounding_control){
 const std::array<ThresholdSink,1>s{{{0x1p-600,0,0}}};
 const std::array<double,1>q{0},x{0x1p600};
 auto r=propose_passive_graph_energy_gap(s,{},q,x);
 TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::Certified);
 TOXAL_REQUIRE(r.gap_upper>=0x1p599&&r.gap_upper<0x1p600);
 const int mode=std::fegetround();
 if(std::fesetround(FE_UPWARD)==0){
    r=propose_passive_graph_energy_gap(s,{},q,x);std::fesetround(mode);
    TOXAL_REQUIRE(r.status==GraphEnergyGapStatus::ArithmeticUnsupported);
 }
}
