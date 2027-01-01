#pragma once
#include "toxal/linalg/passive_graph_nonlinear_tightening.hpp"
namespace toxal::linalg {
enum class GradientBoxStatus { Certified,PrimalUnavailable,DualUnavailable,WorkBudget,ArithmeticRange };
struct GraphGradientBoxOptions {
 NonlinearTighteningOptions solve;
 std::size_t maximum_verification_work{10000000};
};
struct GraphGradientBoxResult {
 GradientBoxStatus status{GradientBoxStatus::PrimalUnavailable};
 std::vector<double> primal_lower,primal_upper,adjoint_lower,adjoint_upper;
 std::vector<GraphBoxInterval> edge_derivative,sink_derivative,source_derivative;
 GraphBoxInterval objective{};
 std::size_t verification_work{},primal_row_checks{},adjoint_row_checks{};
 bool primal_rescued{},adjoint_rescued{};
};
// For a fixed signed functional c^T L^-1 q, certify gradients over the
// simultaneous passive grounded graph parameter box. Exact primal/adjoint
// row certificates are required. Outward-rounded derivative products are
// rigorous finite-model intervals, not extrema or statistical uncertainty.
[[nodiscard]] GraphGradientBoxResult certify_passive_graph_gradient_box(
 std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,std::span<const double> functional,
 std::span<const double> primal_lower,std::span<const double> primal_upper,
 std::span<const double> adjoint_lower,std::span<const double> adjoint_upper,
 std::size_t maximum_verification_work=10000000);
[[nodiscard]] GraphGradientBoxResult enclose_passive_graph_gradient_box(
 std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,std::span<const double> functional,
 const GraphGradientBoxOptions& options={});
}
