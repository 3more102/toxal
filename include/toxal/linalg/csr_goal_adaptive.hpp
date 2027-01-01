#pragma once
#include "toxal/linalg/csr_goal_certificate.hpp"
#include "toxal/linalg/solver_types.hpp"
namespace toxal::linalg {
enum class AdaptiveGoalStatus { GoalMet, RoundLimit, IterationBudget, Stagnation,
    InnerBreakdown, CertificateUnavailable, CertificateConflict };
enum class GoalCorrection { None, Primal, Dual, Both };
struct AdaptiveGoalOptions {
    double absolute_width_tolerance{1e-9}; // full interval width
    std::size_t maximum_rounds{12};
    std::size_t maximum_inner_iterations{8}; // per side, per round
    std::size_t total_iteration_budget{192};
    std::size_t maximum_backtracks{4}; // scales 1,1/2,...
    double inner_relative_tolerance{1e-6};
    PreconditionerType preconditioner{PreconditionerType::Jacobi};
};
struct AdaptiveGoalStep {
    std::size_t primal_iterations{},dual_iterations{},candidate_evaluations{};
    bool primal_attempted{},dual_attempted{},primal_usable{},dual_usable{};
    GoalCorrection accepted{GoalCorrection::None};
    double accepted_scale{},previous_width_upper{},width_upper{},lower{},upper{};
};
struct AdaptiveGoalResult {
    AdaptiveGoalStatus status{AdaptiveGoalStatus::CertificateUnavailable};
    bool enclosure_available{}; // only then are lower/upper meaningful
    double lower{},upper{},width_upper{};
    std::vector<double> primal,dual;
    GoalCertificate last_certificate; // describes last accepted x,z, not intersection
    std::size_t inner_iterations{},certificate_evaluations{};
    std::vector<AdaptiveGoalStep> steps;
};
// Opt-in goal-directed correction. Each round forms bounded native CG
// corrections separately on primal/dual exact-fused residuals, evaluates
// primal-only/dual-only/both candidates, and commits only strict improvement
// of the intersection of independently certified intervals. No residual
// convergence is inferred; a certified goal tolerance is different.
// Invalid inputs/options throw; an unavailable witness or failed numerical
// improvement returns an explicit status. No physical or continuum claim.
[[nodiscard]] AdaptiveGoalResult solve_adaptive_csr_goal(
    const CsrMatrix&,std::span<const double> b,std::span<const double> c,
    const AdaptiveGoalOptions& = {},std::span<const double> weights={},
    std::span<const double> initial_primal={},std::span<const double> initial_dual={});
}
