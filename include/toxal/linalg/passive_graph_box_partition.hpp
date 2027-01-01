#pragma once
#include "toxal/linalg/passive_graph_box.hpp"
#include <limits>
namespace toxal::linalg {
enum class GraphBoxCoordinate { Sink,Conductance,Source };
enum class GraphBoxCoverStatus { Certified,Incomplete,Ungrounded,WorkBudget };
inline constexpr std::size_t graph_box_no_child=std::numeric_limits<std::size_t>::max();
struct GraphBoxCoverNode {
 GraphBoxStatus direct_status{GraphBoxStatus::WitnessRejected};
 std::vector<double> direct_lower,direct_upper;
 GraphBoxCoordinate split_kind{GraphBoxCoordinate::Source};
 std::size_t split_index{},left{graph_box_no_child},right{graph_box_no_child};
 double split_value{};
};
struct GraphBoxCoverOptions {
 GraphBoxOptions box;
 std::size_t maximum_boxes{127},maximum_depth{6},maximum_total_verification_work{100000000},
 maximum_total_factor_work{100000000};
 double target_maximum_width{0};
};
struct GraphBoxCoverResult {
 GraphBoxCoverStatus status{GraphBoxCoverStatus::Incomplete};
 std::vector<double> lower,upper;
 std::vector<GraphBoxCoverNode> proof_tree;
 std::size_t attempted_boxes{},certified_boxes{},leaves{},discarded_subtrees{},verification_work{},factor_work{};
 bool reached_limit{};
};
// Closed-box binary64 midpoint partition. Every successful leaf has a T06
// exact row certificate; parent certificates intersect descendant hulls.
// An incomplete root publishes no proof/enclosure. Certified ancestors may
// replace an incomplete subtree safely. No claim of optimal intervals.
[[nodiscard]] GraphBoxCoverResult partition_passive_graph_box(
 std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,const GraphBoxCoverOptions& options={});
}
