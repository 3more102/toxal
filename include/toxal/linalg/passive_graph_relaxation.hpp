#pragma once
#include "toxal/linalg/passive_graph_kron.hpp"
namespace toxal::linalg {
struct RelaxationInterval {double lower{},upper{};};
enum class GraphRelaxationStatus {Certified,WideCertified,Ungrounded,WorkBudget,FactorUnavailable,ArithmeticRange};
struct GraphRelaxationWitness {
 GraphRelaxationStatus status{GraphRelaxationStatus::ArithmeticRange};
 std::vector<double> positive_weights;
 std::vector<RelaxationInterval> components;
 RelaxationInterval rate;
 std::size_t work{};
};
struct GraphRelaxationOptions {
 KronOptions factor;
 std::size_t maximum_iterations{128},maximum_work{10000000};
 double relative_width_tolerance{1e-8};
};
struct GraphRelaxationResult {
 GraphRelaxationStatus status{GraphRelaxationStatus::ArithmeticRange};
 RelaxationInterval rate,time_constant;
 std::vector<GraphRelaxationWitness> history;
 std::size_t work{},factor_work{},components{};
};
// Exact finite graph Lx=lambda Cx (positive diagonal capacities), minimum
// generalized eigenvalue over all grounded connected components. Positive
// witness componentwise ratio Lw/(Cw) encloses each component's minimum rate.
// Arithmetic is outward binary64; no physical/continuum rate claim.
[[nodiscard]] GraphRelaxationWitness certify_graph_relaxation_rate(
 std::span<const double> capacity,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,std::span<const double> positive_weights,
 std::size_t maximum_work=10000000);
// Reusable inverse iteration separately normalized per component; intersect
// independent certificates. WideCertified still contains the true rate.
[[nodiscard]] GraphRelaxationResult enclose_graph_relaxation_rate(
 std::span<const double> capacity,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,const GraphRelaxationOptions& options={});
}
