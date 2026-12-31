#pragma once

#include "toxal/linalg/conjugate_gradient.hpp"

namespace toxal::linalg {

struct AdditiveSchwarzOptions {
    std::size_t overlap_hops{1}; // 0..2, graph edges
    std::size_t maximum_subdomain_dofs{256}; // 1..512, hard dense factor bound
    std::size_t workers{1}; // 1..32 CPU workers, including caller
};

struct AdditiveSchwarzDiagnostics {
    std::vector<std::size_t> core_sizes;
    std::vector<std::size_t> expanded_sizes;
    std::size_t local_factor_entries{}; // packed dense lower triangle entries
    std::size_t workers_used{};
    std::size_t inverse_applications{};
};
struct AdditiveSchwarzResult {
    SolverResult solver;
    AdditiveSchwarzDiagnostics diagnostics;
};

// Partition contains one core label per DOF, contiguous labels from zero,
// no empty core. Each local subdomain expands by the chosen graph overlap.
// All principal submatrices must be SPD. Matrix must be exactly symmetric;
// global SPD is the caller's responsibility and native CG checks curvature.
// Fixed additive action sum R_i^T A_i^-1 R_i, not restricted Schwarz.
// Local solves run on independent workers; gather sums in strict block order.
// SolverOptions.preconditioner must be None. No global matrix modification.
[[nodiscard]] AdditiveSchwarzResult solve_additive_schwarz_cg(
    const CsrMatrix& matrix,std::span<const double> rhs,
    std::span<const std::size_t> partition,const SolverOptions& options={},
    const AdditiveSchwarzOptions& schwarz={},std::span<const double> initial_guess={});

// A separate diagnostic inverse action, building a fresh hierarchy.
[[nodiscard]] std::vector<double> apply_additive_schwarz(
    const CsrMatrix& matrix,std::span<const double> rhs,
    std::span<const std::size_t> partition,const AdditiveSchwarzOptions& schwarz={});

} // namespace toxal::linalg
