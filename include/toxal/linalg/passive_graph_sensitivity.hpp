#pragma once
#include "toxal/linalg/passive_graph_kron.hpp"
namespace toxal::linalg {
enum class GraphSensitivityStatus { Available,Ungrounded,WorkBudget,FillBudget,Unrepresentable,ResidualScreen };
struct GraphSensitivityOptions {
 KronOptions factor;
 std::size_t maximum_total_work{20000000};
 double relative_residual_tolerance{1e-12};
};
struct GraphSensitivityResult {
 GraphSensitivityStatus status{GraphSensitivityStatus::Unrepresentable};
 std::vector<double> primal,adjoint,edge_derivative,sink_derivative,source_derivative;
 double functional{},primal_relative_residual{},adjoint_relative_residual{};
 std::size_t factor_work{},total_work{},factor_peak_edges{};
};
// Grounded finite steady graph. One all-eliminated star-mesh factor, reused
// for signed load q and functional vector c. Derivatives are for c^T L^-1 q:
// edge- and sink-conductance coordinates and independent load components.
// Relative residual screen is observed componentwise, not a certified
// forward/gradient-error bound. No derivatives on non-available result.
[[nodiscard]] GraphSensitivityResult passive_graph_sensitivity(
 std::span<const double> sink,std::span<const PassiveGraphLink> links,
 std::span<const double> source,std::span<const double> functional_weights,
 const GraphSensitivityOptions& options={});
}
