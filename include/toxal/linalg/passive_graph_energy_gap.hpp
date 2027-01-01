#pragma once
#include "toxal/linalg/passive_graph_nonlinear.hpp"
namespace toxal::linalg {
enum class GraphEnergyGapStatus {
    Certified, DualDomainUnavailable, WorkBudget, ArithmeticRange, ArithmeticUnsupported
};
struct GraphEnergyGapOptions { std::size_t maximum_nodes{1000000},maximum_edges{10000000}; };
struct GraphEnergyGapResult {
    GraphEnergyGapStatus status{GraphEnergyGapStatus::ArithmeticRange};
    // Sound upper on primal objective minus infimum for the exact-real graph.
    // No unique minimizer assumption, distance/error-in-fields or physical claim.
    double gap_upper{};
    std::vector<double> edge_gap_upper,node_gap_upper;
    std::vector<double> dual_sink_lower,dual_sink_upper,edge_flux;
};
// Potential Phi(x)=sum_e g_e*(x_a-x_b)^2/2 + sum_i
// [s_i*x_i^2/2+h_i*max(x_i-t_i,0)^2/2-q_i*x_i].
// An arbitrary supplied finite oriented edge flux p defines exact-real
// balanced sink dual y=q-B^T p; outward domain verification and nonnegative
// Fenchel/Bregman gaps give a stable primal-dual energy-gap upper bound.
// No subtraction of large primal and dual objectives, and no spatial/model
// error or physical certification. Non-Certified statuses withhold all data.
// Requires checked IEEE binary64 nearest/gradual/no-excess/no-fast-math.
[[nodiscard]] GraphEnergyGapResult certify_passive_graph_energy_gap(
    std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
    std::span<const double> source,std::span<const double> field,std::span<const double> oriented_flux,
    const GraphEnergyGapOptions& options={});
// Convenience witness proposal p=rounded(g*(x_a-x_b)); verification remains
// exactly the same independent Fenchel certificate, never trusts the proposal.
[[nodiscard]] GraphEnergyGapResult propose_passive_graph_energy_gap(
    std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
    std::span<const double> source,std::span<const double> field,
    const GraphEnergyGapOptions& options={});
}
