#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_box_partition.hpp"
#include <cmath>
#include <stdexcept>
using namespace toxal::linalg;
TOXAL_TEST(graph_box_partition_scalar_tightens){
 std::vector<GraphBoxInterval>s{{1,4}},q{{1,3}};
 auto single=enclose_passive_graph_box(s,{},q);
 auto r=partition_passive_graph_box(s,{},q);
 TOXAL_REQUIRE(single.status==GraphBoxStatus::Certified&&r.status==GraphBoxCoverStatus::Certified&&r.leaves>1);
 TOXAL_REQUIRE(r.lower[0]>single.lower[0]&&r.upper[0]<=single.upper[0]&&r.lower[0]<=.25&&r.upper[0]>=3);
 TOXAL_REQUIRE(r.proof_tree.size()==2*r.leaves-1);
}
TOXAL_TEST(graph_box_partition_rescues_failed_barrier){
 std::vector<GraphBoxInterval>s{{1,1},{0,0}},q{{1,1},{1,1}};std::vector<GraphBoxLink>e{{0,1,{1,3}}};
 TOXAL_REQUIRE(enclose_passive_graph_box(s,e,q).status==GraphBoxStatus::BarrierUnavailable);
 GraphBoxCoverOptions o;o.maximum_depth=5;o.maximum_boxes=127;
 auto r=partition_passive_graph_box(s,e,q,o);
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::Certified&&r.leaves>1);
 TOXAL_REQUIRE(r.proof_tree.front().direct_status==GraphBoxStatus::BarrierUnavailable);
 TOXAL_REQUIRE(r.lower[0]<=2&&r.upper[0]>=2&&r.lower[1]<=7./3&&r.upper[1]>=3);
}
TOXAL_TEST(graph_box_partition_budget_returns_parent_or_no_claim){
 std::vector<GraphBoxInterval>s{{1,4}},q{{1,3}};GraphBoxCoverOptions o;o.maximum_boxes=1;
 auto single=enclose_passive_graph_box(s,{},q),base=single;
 auto r=partition_passive_graph_box(s,{},q,o);
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::Certified&&r.leaves==1&&r.reached_limit&&r.lower==single.lower&&r.upper==single.upper);
 r=partition_passive_graph_box(std::vector<GraphBoxInterval>{{1,1},{0,0}},std::vector<GraphBoxLink>{{0,1,{1,3}}},std::vector<GraphBoxInterval>{{1,1},{1,1}},o);
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::WorkBudget&&r.lower.empty()&&r.proof_tree.empty());
 o.maximum_boxes=127;o.maximum_total_factor_work=1;
 r=partition_passive_graph_box(s,{},q,o);TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::WorkBudget&&r.proof_tree.empty()&&r.factor_work<=1);
}
TOXAL_TEST(graph_box_partition_ungrounded_and_unsplittable){
 auto r=partition_passive_graph_box(std::vector<GraphBoxInterval>{{0,1}},{},std::vector<GraphBoxInterval>{{1,1}});
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::Ungrounded&&r.lower.empty());
 r=partition_passive_graph_box(std::vector<GraphBoxInterval>{{1,std::nextafter(1.,2.)}},{},std::vector<GraphBoxInterval>{{1,1}});
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::Certified&&r.leaves==1);
}
TOXAL_TEST(graph_box_partition_zero_target_and_invalid_depth){
 std::vector<GraphBoxInterval>s{{1,2}},q{{0,0}};
 auto r=partition_passive_graph_box(s,{},q);
 TOXAL_REQUIRE(r.status==GraphBoxCoverStatus::Certified&&r.lower[0]==0&&r.upper[0]==0&&r.attempted_boxes==1);
 GraphBoxCoverOptions o;o.maximum_depth=65;bool bad=false;
 try{(void)partition_passive_graph_box(s,{},q,o);}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
}
