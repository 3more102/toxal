#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace toxal::linalg {

enum class PreconditionerType {
    None,
    Jacobi,
    IncompleteCholesky0, // Strict unshifted natural-order IC(0), CG only.
    ShiftedIncompleteCholesky0, // Opt-in bounded diagonal-shift recovery, CG only.
    IncompleteLu0, // Natural-order row-equilibrated ILU(0), GMRES/BiCGSTAB.
    SafeguardedIncompleteLu0 // Pivot floor in preconditioner only.
};

struct SolverOptions {
    std::size_t max_iterations{1000};
    double relative_tolerance{1.0e-10};
    double absolute_tolerance{1.0e-14};
    PreconditionerType preconditioner{PreconditionerType::None};
};

struct SolverResult {
    std::vector<double> solution;
    bool converged{false};
    std::size_t iterations{0};
    double initial_residual_norm{0.0};
    double residual_norm{0.0};
    std::string message;
    // Only populated by ShiftedIncompleteCholesky0. The shift is relative
    // to the input diagonal and affects the preconditioner, not the system.
    double ic0_relative_shift{};
    std::size_t ic0_factor_attempts{};
    // Only populated by ILU(0) modes. No modification of the original A.
    std::size_t ilu0_modified_pivots{};
    std::size_t ilu0_stored_nonzeros{};
    double ilu0_minimum_relative_pivot{};
    double ilu0_maximum_multiplier{};
};

} // namespace toxal::linalg
