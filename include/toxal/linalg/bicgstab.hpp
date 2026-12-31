#pragma once

#include "toxal/linalg/csr_matrix.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <span>

namespace toxal::linalg {

// Solves A*x=b using BiCGSTAB for general nonsymmetric square systems.
// A successful solve satisfies the recomputed physical residual criterion.
// Iteration-limit and breakdown exits report the residual of the returned
// iterate, not the recurrence estimate. On breakdown it is +infinity if
// the iterate or physical residual norm is not representable in double.
// Krylov corrections use power-of-two residual scaling and angle-based
// breakdown tests. Matvecs, coefficients and the solution must fit in double.
// Jacobi requires a finite, nonzero diagonal with representable reciprocal.
// ILU(0) modes apply a fixed row-equilibrated incomplete LU preconditioner.
[[nodiscard]] SolverResult solve_bicgstab(
    const CsrMatrix& matrix,
    std::span<const double> right_hand_side,
    const SolverOptions& options = {},
    std::span<const double> initial_guess = {}
);

} // namespace toxal::linalg
