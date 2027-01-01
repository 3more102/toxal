#include "test_framework.hpp"
#include "toxal/linalg/csr_schur_certificate.hpp"
#include "toxal/linalg/passive_graph_interval_identification.hpp"
#include "toxal/linalg/passive_graph_nonlinear_box.hpp"
#include <array>
#include <cmath>
using namespace toxal::linalg;

TOXAL_TEST(g6_wave2_identification_to_nonlinear_enclosure) {
    // Synthetic grounded two-node graph: g=2, s0=3, s1=4.
    // Two independent exact-as-supplied field/load pairs identify all coefficients.
    const std::array<IdentificationEdge,1> edges{{{0,1}}};
    const std::array<std::size_t,2> sink_nodes{0,1};
    const std::array<GraphSteadyObservation,2> observations{
        GraphSteadyObservation{{1,0},{5,-2}},
        GraphSteadyObservation{{0,1},{-2,6}}};
    auto id=identify_passive_graph(2,edges,sink_nodes,observations);
    TOXAL_REQUIRE(id.status==GraphIdentificationStatus::Available);
    TOXAL_REQUIRE(std::abs(id.edge_conductance[0]-2)<1e-12);
    TOXAL_REQUIRE(std::abs(id.sink_conductance[0]-3)<1e-12);
    TOXAL_REQUIRE(std::abs(id.sink_conductance[1]-4)<1e-12);
    const std::array<GraphBoundedObservation,2> bounded{
        GraphBoundedObservation{{1,0},{{5,5},{-2,-2}}},
        GraphBoundedObservation{{0,1},{{-2,-2},{6,6}}}};
    const std::array<GraphBoxInterval,3> prior{{{1,8},{1,8},{1,8}}};
    const auto contraction=contract_passive_graph_parameters(2,edges,sink_nodes,bounded,prior);
    TOXAL_REQUIRE(contraction.status==IntervalIdentificationStatus::Enclosure);
    for(std::size_t i=0;i<3;++i){
        const double truth=double(i+2);
        TOXAL_REQUIRE(contraction.parameters[i].low<=truth);
        TOXAL_REQUIRE(contraction.parameters[i].high>=truth);
        TOXAL_REQUIRE(contraction.parameters[i].high-contraction.parameters[i].low<1e-5);
    }
    // Threshold sinks: exact known root x=(1,1/2) under q=(5,5/4).
    // Feed jointly surviving interval parameters (not merely best point fit)
    // into the nonlinear box verifier. Check independently known binary root.
    const std::array<ThresholdSinkBox,2> sinks{{
        {contraction.parameters[1],{2,2},{0.5,0.5}},
        {contraction.parameters[2],{1,1},{0.25,0.25}}}};
    const std::array<GraphBoxLink,1> links{{{0,1,contraction.parameters[0]}}};
    const std::array<GraphBoxInterval,2> loads{{{5,5},{1.25,1.25}}};
    auto box=enclose_nonlinear_graph_box(sinks,links,loads);
    TOXAL_REQUIRE(box.status==NonlinearBoxStatus::Certified);
    TOXAL_REQUIRE(box.lower[0]<=1&&box.upper[0]>=1);
    TOXAL_REQUIRE(box.lower[1]<=0.5&&box.upper[1]>=0.5);
    TOXAL_REQUIRE(box.maximum_width<1e-4);
    const std::array<ThresholdSink,2> exact_sinks{{{3,2,0.5},{4,1,0.25}}};
    const std::array<PassiveGraphLink,1> exact_links{{{0,1,2}}};
    const std::array<double,2> exact_loads{5,1.25};
    auto point=solve_nonlinear_passive_graph(exact_sinks,exact_links,exact_loads);
    TOXAL_REQUIRE(point.status==NonlinearGraphStatus::Certified);
    TOXAL_REQUIRE(point.lower[0]<=1&&point.upper[0]>=1);
    TOXAL_REQUIRE(point.lower[1]<=0.5&&point.upper[1]>=0.5);
    TOXAL_REQUIRE(box.lower[0]<=point.field[0]&&box.upper[0]>=point.field[0]);
    TOXAL_REQUIRE(box.lower[1]<=point.field[1]&&box.upper[1]>=point.field[1]);
}

TOXAL_TEST(g6_wave2_kron_response_to_schur_certificate) {
    // Three-node star: exact interior pivot=8, links 2 and 4, sink=2.
    // Elimination produces retained link=1 and sinks=(1/2,1).
    // The Schur directional quadratic form for z=(1,-1) is exactly 11/2.
    const std::array<double,3> sink{0,0,2},source{};
    const std::array<PassiveGraphLink,2> links{{{0,2,2},{1,2,4}}};
    const std::array<std::size_t,2> retained{0,1};
    auto reduced=reduce_passive_graph(sink,links,source,retained);
    TOXAL_REQUIRE(reduced.status==KronStatus::Reduced);
    TOXAL_REQUIRE(reduced.links.size()==1&&reduced.links[0].conductance==1);
    TOXAL_REQUIRE(reduced.sink[0]==0.5&&reduced.sink[1]==1.0);
    const auto a=CsrMatrix::from_triplets(1,1,{{0,0,8}});
    const std::array<double,2> b{-2,-4}, x{-0.25,-0.5}, probe{1,-1};
    const std::array<double,4> c{2,0,0,4};
    const auto response=certify_csr_block_response(a,2,b,x);
    TOXAL_REQUIRE(response.status==BlockResponseStatus::Certified);
    const auto proof=certify_csr_schur(a,2,b,c,x,{},{},probe);
    TOXAL_REQUIRE(proof.status==SchurStatus::Enclosed);
    TOXAL_REQUIRE(proof.sign==SchurSign::NonnegativeVerified);
    const double energy=4*reduced.links[0].conductance+reduced.sink[0]+reduced.sink[1];
    TOXAL_REQUIRE(energy==5.5);
    TOXAL_REQUIRE(proof.direction_lower<=energy&&proof.direction_upper>=energy);
}
