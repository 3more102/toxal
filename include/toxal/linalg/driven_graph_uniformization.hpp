#pragma once
#include "toxal/linalg/passive_graph_uniformization.hpp"
namespace toxal::linalg {
struct DrivenGraphTransientResult {
 PassiveGraphStatus status{PassiveGraphStatus::Unrepresentable};
 std::vector<double> field;
 std::size_t slices{},terms{};
 double temperature_truncation_estimate{},sink_energy_truncation_estimate{};
 double weighted_energy_initial{},weighted_energy_final{},injected_energy{},sink_energy{},balance_defect{};
};
// Constant signed source power on a finite passive RC graph, sink at zero
// reference. Analytic affine uniformization omitted-tail estimates exclude
// floating arithmetic error and model/discretization error. No partial field.
[[nodiscard]] DrivenGraphTransientResult propagate_driven_passive_graph(
 std::span<const double> capacities,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,std::span<const double> initial,
 std::span<const double> source_power,double time,const PassiveGraphOptions& options={});
}
