#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_nonlinear_tightening.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(nonlinear_tightening_preserves_certified_witness){
 std::vector<ThresholdSinkBox>s{{{1,1},{0,0},{0,0}},{{0,0},{0,0},{0,0}}};
 std::vector<GraphBoxLink>e{{0,1,{1,1.5}}};std::vector<GraphBoxInterval>q{{1,1},{1,1}};
 auto r=tighten_nonlinear_graph_box(s,e,q);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Certified&&!r.rescued&&!r.proof.empty());
 TOXAL_REQUIRE(r.lower[0]>=r.initial_lower[0]&&r.upper[0]<=r.initial_upper[0]);
 TOXAL_REQUIRE(r.lower[1]>r.initial_lower[1]||r.upper[1]<r.initial_upper[1]);
 TOXAL_REQUIRE(verify_nonlinear_graph_box(s,e,q,r.lower,r.upper).status==NonlinearBoxStatus::Certified);
}
TOXAL_TEST(nonlinear_tightening_rescues_bad_barrier){
 std::vector<ThresholdSinkBox>s{{{1,1},{0,0},{0,0}},{{0,0},{0,0},{0,0}}};
 std::vector<GraphBoxLink>e{{0,1,{1,3}}};std::vector<GraphBoxInterval>q{{1,1},{1,1}};
 auto r=tighten_nonlinear_graph_box(s,e,q);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Certified&&r.rescued&&r.initial_status==NonlinearBoxStatus::BarrierUnavailable);
 TOXAL_REQUIRE(r.lower[0]<=2&&r.upper[0]>=2&&r.lower[1]<=7./3&&r.upper[1]>=3);
}
TOXAL_TEST(nonlinear_tightening_signed_hinge_and_grounding){
 std::vector<ThresholdSinkBox>s{{{1,2},{2,4},{1,2}}};std::vector<GraphBoxInterval>q{{-6,8}};
 auto r=tighten_nonlinear_graph_box(s,{},q);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Certified&&r.lower[0]<=-6&&r.upper[0]>=4);
 s[0].baseline={0,1};r=tighten_nonlinear_graph_box(s,{},q);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Unavailable&&r.lower.empty());
}
TOXAL_TEST(nonlinear_tightening_resource_controls_fail_closed){
 std::vector<ThresholdSinkBox>s{{{1,1},{0,0},{0,0}},{{0,0},{0,0},{0,0}}};
 std::vector<GraphBoxLink>e{{0,1,{1,1.5}}};std::vector<GraphBoxInterval>q{{1,1},{1,1}};
 NonlinearTighteningOptions o;o.maximum_row_checks=0;
 auto r=tighten_nonlinear_graph_box(s,e,q,o);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Certified&&r.reached_limit&&r.proof.empty()&&r.lower==r.initial_lower&&r.upper==r.initial_upper);
 e[0].conductance.high=3;o.maximum_proposal_sweeps=0;r=tighten_nonlinear_graph_box(s,e,q,o);
 TOXAL_REQUIRE(r.status==NonlinearTighteningStatus::Unavailable&&r.lower.empty());
}
