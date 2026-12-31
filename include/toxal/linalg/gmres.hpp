#pragma once

#include "toxal/linalg/csr_matrix.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <cstddef>
#include <span>

namespace toxal::linalg {

struct GmresOptions {
    SolverOptions solver{};
    std::size_t restart{30};
};

// Solves A*x=b using restarted GMRES for general nonsymmetric square systems.
// Jacobi preconditioning is applied on the right and requires a finite,
// nonzero matrix diagonal. ILU(0) modes also apply on the right using one
// reusable row-equilibrated LU factor. max_iterations counts Arnoldi steps across restarts.
// Approximate happy breakdown is not successful convergence: if its audited
// true residual improved but misses the tolerance, retry from that residual
// within the same budget. Stagnation terminates and unsuccessful retries
// retain the best audited retry iterate. Certification uses the native
// binary64 matrix-vector residual, not arbitrary-precision arithmetic.
[[nodiscard]] SolverResult solve_gmres(
    const CsrMatrix& matrix,
    std::span<const double> right_hand_side,
    const GmresOptions& options = {},
    std::span<const double> initial_guess = {}
);

} // namespace toxal::linalg
