#pragma once
#include "toxal/linalg/conjugate_gradient.hpp"
#include <optional>
namespace toxal::linalg {
struct WeightedGraphEdge {
    std::size_t first{},second{};
    double weight{}; // finite positive, one record per undirected pair
};
struct GraphLaplacianComponentAudit {
    std::size_t nodes{};
    double mean_absolute_upper{};
    double exact_residual_l1_upper{};
    // Positive lower spectral-gap estimate from deterministic spanning tree.
    // Isolated vertex has no nonconstant spectrum (empty optional).
    std::optional<double> spectral_gap_lower;
    // Error bound for the actual returned field relative to exact zero-mean
    // graph solution, using tree gap and exact-input residual/mean bounds.
    std::optional<double> solution_l2_error_upper;
};
struct CompatibleGraphLaplacianResult {
    SolverResult augmented_solver;
    std::vector<double> values;
    std::vector<std::size_t> component_labels;
    std::vector<GraphLaplacianComponentAudit> components;
    double original_exact_residual_norm{},original_residual_target{};
    bool original_residual_pass{},converged{};
};
// Connected components of a declared positive weighted undirected graph.
// Exact binary64-input per-component sum of RHS must vanish; no silent load
// projection. A matrix-free SPD rank-one constant-mode augmentation enables
// native CG without an arbitrary pinned node; final field is mean-centered.
// None/Jacobi only. Original graph action/compatibility evaluated with exact
// product accumulator, with separate residual and component error diagnostics.
// Discrete represented graph only, not continuum/proportional error guarantee.
[[nodiscard]] CompatibleGraphLaplacianResult solve_compatible_graph_laplacian(
    std::size_t nodes,std::span<const WeightedGraphEdge> edges,
    std::span<const double> rhs,const SolverOptions& = {});
}
