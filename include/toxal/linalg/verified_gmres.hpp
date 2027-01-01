#pragma once

#include "toxal/linalg/gmres.hpp"

namespace toxal::linalg {

// Endpoints enclose the exact nonnegative quantity in binary64. If the
// quantity exceeds the finite range, the upper endpoint is +infinity.
struct ExactMagnitudeBracket {
    double lower{};
    double upper{};
};

struct VerifiedGmresOptions {
    std::size_t outer_limit{8};
    std::size_t inner_limit{1000};
    std::size_t restart{30};
    std::size_t backtrack_limit{12};
    double relative_tolerance{1e-12};
    double absolute_tolerance{1e-15};
    double inner_relative_tolerance{1e-4};
    PreconditionerType preconditioner{PreconditionerType::Jacobi};
};

enum class VerifiedGmresStatus {
    Converged, OuterLimit, InnerBreakdown, RepresentableStagnation,
    DefectOutsideBinary64
};

struct VerifiedGmresStep {
    std::size_t inner_iterations{};
    std::size_t trial_evaluations{};
    bool inner_converged{};
    bool accepted{};
    double scale{};
    ExactMagnitudeBracket residual{};
};

struct VerifiedGmresResult {
    std::vector<double> solution;
    VerifiedGmresStatus status{VerifiedGmresStatus::OuterLimit};
    bool converged{};
    ExactMagnitudeBracket initial_residual{}, final_residual{}, target{};
    std::size_t residual_evaluations{}, total_inner_iterations{};
    std::vector<VerifiedGmresStep> steps;
};

// Opt-in defect correction for general square finite CSR systems. A solution
// is accepted only when its exact (real arithmetic on the binary64 inputs)
// infinity norm of b-A*x passes max(abs_tol, rel_tol*max(abs(b))). Neither
// target nor residual is rounded before this comparison; reported brackets
// are only for reporting. Non-convergent returns preserve the last exact
// audited iterate. This is a residual gate, NOT a bound on forward error,
// uniqueness, or model/physical accuracy. Nearest-even rounding and gradual underflow required.
[[nodiscard]] VerifiedGmresResult solve_verified_gmres(
    const CsrMatrix&, std::span<const double> rhs,
    const VerifiedGmresOptions& = {}, std::span<const double> initial = {});
} // namespace toxal::linalg
