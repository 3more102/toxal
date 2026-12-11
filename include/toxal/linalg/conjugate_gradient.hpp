#pragma once

#include "toxal/linalg/csr_matrix.hpp"
#include "toxal/linalg/incomplete_cholesky.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace toxal::linalg {

struct CgMatvecStageTimings {
    double seconds{};
    std::size_t calls{};
};

// Optional non-overlapping CG timing breakdown. Matrix-vector accounting
// includes initial and certified true residuals. An identity preconditioner
// has no applications to count. Vector work and validation are not timed.
struct ConjugateGradientTimings {
    double setup_seconds{};
    double matvec_seconds{};
    double preconditioner_seconds{};
    std::size_t matvec_calls{};
    std::size_t preconditioner_calls{};
    std::size_t factor_builds{};
    // Components of the matvec aggregate. True-residual products include
    // certification, restarts, limit exits and breakdown audits if computed.
    CgMatvecStageTimings initial_matvec;
    CgMatvecStageTimings direction_matvec;
    CgMatvecStageTimings true_residual_matvec;
};

// Solves A*x=b using conjugate gradients. A must be symmetric positive-definite.
// Jacobi preconditioning requires a finite, strictly positive matrix diagonal.
// IC(0) uses an unshifted natural-order zero-fill factor; CachedConjugateGradient
// can retain that factor across solves with an identical CSR matrix.
// At the iteration limit, a nonconverged result reports the residual of the
// returned field, not the recurrence estimate.
[[nodiscard]] SolverResult solve_conjugate_gradient(
    const CsrMatrix& matrix,
    std::span<const double> right_hand_side,
    const SolverOptions& options = {},
    std::span<const double> initial_guess = {}
);

// Instance-owned cache for repeated CG solves. IC(0) is reused only when
// dimensions, sparsity and every stored coefficient are exactly identical.
// Any changed matrix rebuilds the factor; non-IC(0) options use ordinary CG.
// Keep one cache per simulation/integration; instances are not thread-safe.
class CachedConjugateGradient {
public:
    [[nodiscard]] SolverResult solve(
        const CsrMatrix& matrix,
        std::span<const double> right_hand_side,
        const SolverOptions& options = {},
        std::span<const double> initial_guess = {}
    );

    [[nodiscard]] std::size_t factor_builds() const noexcept { return factor_builds_; }

private:
    std::optional<CsrMatrix> cached_matrix_;
    std::optional<IncompleteCholesky0> cached_factor_;
    std::size_t factor_builds_{0};
};

} // namespace toxal::linalg
