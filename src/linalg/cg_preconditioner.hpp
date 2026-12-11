#pragma once

#include "toxal/linalg/conjugate_gradient.hpp"

namespace toxal::linalg::detail {

// For internal callers supplying an SPD, fixed linear inverse action. Context
// and every referenced resource must outlive the solve.
struct CgInverseAction {
    void* context;
    void (*apply)(void*, std::span<const double>, std::span<double>);
};

[[nodiscard]] SolverResult solve_cg_with_inverse_action(
    const CsrMatrix&, std::span<const double>, const SolverOptions&, CgInverseAction,
    std::span<const double> initial_guess = {}, ConjugateGradientTimings* timings = nullptr);

// Profile a standard preconditioner without owning or copying the CSR matrix.
[[nodiscard]] SolverResult solve_cg_profiled(
    const CsrMatrix&, std::span<const double>, const SolverOptions&,
    std::span<const double> initial_guess, ConjugateGradientTimings&);

} // namespace toxal::linalg::detail
