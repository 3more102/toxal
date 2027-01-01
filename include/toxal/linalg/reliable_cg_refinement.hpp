#pragma once
#include "toxal/linalg/conjugate_gradient.hpp"
namespace toxal::linalg {
// Exact binary64-input b-A*x products and accumulation, rounded once per row
// to binary64 (nearest-even). This can expose a residual hidden by separately
// rounding A*x before subtraction. Finite inputs; nearest rounding required.
[[nodiscard]] std::vector<double> exact_csr_residual(
    const CsrMatrix&,std::span<const double> rhs,std::span<const double> x);
enum class RefinedCgStatus { Converged, OuterLimit, InnerBreakdown, RepresentableStagnation };
struct RefinedCgOptions {
    std::size_t maximum_outer_iterations{8};
    std::size_t maximum_inner_iterations{1000};
    std::size_t maximum_backtracks{12}; // trial scale 1, 1/2, ...
    double relative_tolerance{1e-12};
    double absolute_tolerance{1e-15};
    double inner_relative_tolerance{1e-4};
    double minimum_relative_residual_decrease{1e-4};
    PreconditionerType preconditioner{PreconditionerType::Jacobi};
};
struct RefinedCgStep {
    std::size_t inner_iterations{},trial_evaluations{};
    bool inner_converged{},accepted{};
    double previous_exact_residual{},accepted_exact_residual{},accepted_scale{};
};
struct RefinedCgResult {
    std::vector<double> solution;
    RefinedCgStatus status{RefinedCgStatus::OuterLimit};
    bool converged{};
    double initial_exact_residual{},final_exact_residual{},target{};
    std::size_t residual_evaluations{},total_inner_iterations{};
    std::vector<RefinedCgStep> steps;
};
// Bounded defect correction on the original symmetric CSR: native CG solves
// A*delta=r, then a representable update is accepted only if the independently
// exact-fused residual norm decreases sufficiently or meets the target.
// Inner iteration-limit corrections can be used; earlier breakdown cannot.
// Numerical residual gate only; global SPD remains caller's responsibility,
// and no forward-error certificate is inferred for ill-conditioned systems.
[[nodiscard]] RefinedCgResult solve_refined_conjugate_gradient(
    const CsrMatrix&,std::span<const double> rhs,const RefinedCgOptions& = {},
    std::span<const double> initial_guess = {});
}
