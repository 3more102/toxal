#pragma once
#include "toxal/linalg/driven_graph_uniformization.hpp"
#include <limits>
namespace toxal::linalg {
struct DrivenGraphSegment {
 std::vector<double> capacities,sink,source_power;
 std::vector<PassiveGraphLink> links;
 double duration{};
};
struct DrivenGraphScheduleOptions {
 PassiveGraphOptions segment_solver{};
 std::size_t maximum_segments{1024},maximum_total_slices{65536},maximum_total_operator_work{100000000};
 double maximum_temperature_truncation_estimate{std::numeric_limits<double>::max()};
 double maximum_sink_truncation_estimate{std::numeric_limits<double>::max()};
};
enum class DrivenGraphScheduleStatus {Converged,SegmentBudget,SliceBudget,WorkBudget,TermBudget,EstimateBudget,Unrepresentable};
struct DrivenGraphSegmentLedger {
 double duration{},energy_before_jump{},energy_after_jump{},jump_defect{},energy_final{},injected{},sink_integral{};
 double cumulative_temperature_truncation_estimate{},cumulative_sink_truncation_estimate{};
 std::size_t slices{},terms{};
};
struct DrivenGraphScheduleResult {
 DrivenGraphScheduleStatus status{DrivenGraphScheduleStatus::Unrepresentable};
 std::vector<double> field;
 std::vector<DrivenGraphSegmentLedger> ledger;
 std::size_t completed_segments{},slices{},terms{},operator_work{};
 double initial_energy{},final_energy{},injected_energy{},sink_energy{},capacity_jump_defect{},balance_defect{};
 double temperature_truncation_estimate{},sink_energy_truncation_estimate{};
};
// Explicit piecewise constant finite thermal RC model. Instantaneous
// capacity changes conserve each node's represented model enthalpy C*T
// in exact arithmetic (not temperature), no implicit ambient shift.
// Numerical truncation estimates exclude floating arithmetic and model error.
[[nodiscard]] DrivenGraphScheduleResult propagate_driven_graph_schedule(
 std::span<const DrivenGraphSegment> segments,std::span<const double> initial,
 const DrivenGraphScheduleOptions& options={});
}
