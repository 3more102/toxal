#pragma once
#include "toxal/linalg/passive_graph_identification.hpp"
#include "toxal/linalg/passive_graph_box.hpp"
namespace toxal::linalg {
struct GraphBoundedObservation {
 std::vector<double> field;
 std::vector<GraphBoxInterval> source;
};
struct GraphIdentificationCut {
 std::size_t row{},parameter{};
 bool raise_lower{};
 double value{};
};
enum class IntervalIdentificationStatus { Enclosure,Infeasible,BudgetLimited,Unrepresentable };
struct IntervalIdentificationOptions {
 std::size_t maximum_sweeps{8},bisections_per_side{24},maximum_row_checks{1000000},maximum_cuts{100000},maximum_terms{1000000};
};
struct IntervalIdentificationResult {
 IntervalIdentificationStatus status{IntervalIdentificationStatus::Enclosure};
 std::vector<GraphBoxInterval> parameters;
 std::vector<GraphIdentificationCut> proof;
 std::vector<double> feasible_midpoint;
 std::size_t row_checks{},sweeps{},infeasible_row{static_cast<std::size_t>(-1)};
};
// Fixed exact-as-supplied binary64 fields, nonnegative finite parameter prior,
// and bounded loads. Every discarded slice has an exact row contradiction.
// Surviving parameters enclose ALL continuous feasible parameter vectors;
// they are not an existence claim unless feasible_midpoint is nonempty.
// BudgetLimited may retain a sound partial enclosure; empty means no result.
[[nodiscard]] IntervalIdentificationResult contract_passive_graph_parameters(
 std::size_t nodes,std::span<const IdentificationEdge> edges,
 std::span<const std::size_t> sink_nodes,std::span<const GraphBoundedObservation> observations,
 std::span<const GraphBoxInterval> prior,const IntervalIdentificationOptions& options={});
}
