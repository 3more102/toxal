#pragma once
#include <cstddef>
#include <span>
#include <vector>
namespace toxal::linalg {
struct IdentificationEdge {std::size_t a{},b{};};
struct GraphSteadyObservation {std::vector<double> field,source;};
enum class GraphIdentificationStatus { Available,RankUnproven,NumericallyIllConditioned,ResidualRejected,Nonpassive,WorkBudget,Unrepresentable };
struct GraphIdentificationOptions {
 std::size_t maximum_entries{1000000},maximum_work{100000000};
 double relative_rank_tolerance{1e-12},maximum_scaled_condition{1e10},relative_residual_tolerance{1e-10};
};
struct GraphIdentificationResult {
 GraphIdentificationStatus status{GraphIdentificationStatus::RankUnproven};
 std::vector<double> edge_conductance,sink_conductance;
 std::size_t modular_rank{},numerical_rank{},rows{},columns{},work{};
 unsigned rank_witness_prime{};
 double scaled_triangular_condition{},relative_residual{};
};
// Identify all declared edge and sink coefficients (no undeclared sink).
// Exact modular rank is a sufficient column-independence witness for the
// binary64 observed field inputs. Numerical least squares/conditioning and
// residual screens are not confidence intervals or noisy-field calibration.
[[nodiscard]] GraphIdentificationResult identify_passive_graph(
 std::size_t nodes,std::span<const IdentificationEdge> edges,
 std::span<const std::size_t> sink_nodes,std::span<const GraphSteadyObservation> observations,
 const GraphIdentificationOptions& options={});
}
