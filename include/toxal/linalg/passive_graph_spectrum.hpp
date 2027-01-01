#pragma once
#include "toxal/linalg/passive_graph_uniformization.hpp"
namespace toxal::linalg {
enum class GraphSpectrumStatus {Certified,WideCertified,Indeterminate,WorkBudget,ArithmeticRange};
struct GraphInertiaPivot {std::size_t first{},second{}; bool pair{},negative{};};
struct GraphInertiaResult {
 GraphSpectrumStatus status{GraphSpectrumStatus::Indeterminate};
 std::size_t negative{},positive{},work{};
 std::vector<GraphInertiaPivot> pivots;
};
struct GraphSpectrumOptions {
 std::size_t maximum_nodes{128},maximum_work{100000000},maximum_iterations{80};
 double absolute_tolerance{1e-10},relative_tolerance{1e-9};
};
struct GraphSpectrumProbe {double shift{}; GraphInertiaResult inertia;};
struct GraphSpectrumResult {
 GraphSpectrumStatus status{GraphSpectrumStatus::Indeterminate};
 double lower{},upper{}; std::size_t work{};
 std::vector<GraphSpectrumProbe> probes;
};
// Count eigenvalues strictly below shift for L x = lambda C x on a finite
// passive graph. Outward binary64 LDL congruences; uncertain shifts abstain.
// A Certified result excludes eigenvalues exactly at that shift.
[[nodiscard]] GraphInertiaResult certify_graph_inertia(std::span<const double> capacity,
 std::span<const double> sink,std::span<const PassiveGraphLink> links,double shift,
 const GraphSpectrumOptions& options={});
// Enclose the zero-based ordered eigenvalue, including multiplicity. A
// WideCertified result retains a valid bracket without the target width.
[[nodiscard]] GraphSpectrumResult enclose_graph_eigenvalue(std::span<const double> capacity,
 std::span<const double> sink,std::span<const PassiveGraphLink> links,std::size_t index,
 const GraphSpectrumOptions& options={});
}
