#pragma once

#include "toxal/linalg/conjugate_gradient.hpp"
#include <span>
#include <vector>

namespace toxal::linalg {

// Graph aggregation for anchored scalar diffusion M-matrices: exactly
// symmetric, finite, strictly positive diagonal, nonpositive off-diagonal,
// weak row diagonal dominance and an anchor in every connected component.
// This deliberately does NOT claim support for arbitrary SPD matrices.
struct AlgebraicMultigridOptions {
    std::size_t aggregate_size{4}; // 2..8
    std::size_t coarse_size{16};  // 1..64; bounded dense terminal solve
    std::size_t max_levels{32};   // 1..64
    // 1 preserves the original point smoother. Larger values enable
    // disjoint graph-derived strong-connection principal block sweeps.
    std::size_t smoother_block_size{1}; // 1..64
    double strong_connection_ratio{.25}; // (0,1], relative to both endpoint maxima
};
struct AlgebraicMultigridResult {
    SolverResult solver;
    std::vector<std::size_t> level_sizes;
    std::vector<std::size_t> level_nonzeros;
    std::size_t inverse_applications{};
    // Zero for dense terminal; point mode has n singleton blocks, no factors.
    std::vector<std::size_t> level_smoother_blocks,level_max_smoother_block,level_smoother_factor_entries;
};

// One graph hierarchy, fixed symmetric smoother/coarse correction per PCG
// iteration. SolverOptions.preconditioner must be None: AMG owns that action.
// Matrix and loads remain unchanged; true residual is native CG's certificate.
[[nodiscard]] AlgebraicMultigridResult solve_algebraic_multigrid_cg(
    const CsrMatrix& matrix, std::span<const double> rhs,
    const SolverOptions& options = {}, const AlgebraicMultigridOptions& multigrid = {},
    std::span<const double> initial_guess = {});

// A standalone V-cycle for diagnostics and independent SPD tests; builds
// a fresh hierarchy. Useful for a reproducible single inverse action, not
// an efficient repeated public preconditioner API.
[[nodiscard]] std::vector<double> apply_algebraic_multigrid(
    const CsrMatrix& matrix, std::span<const double> rhs,
    const AlgebraicMultigridOptions& multigrid = {});

} // namespace toxal::linalg
