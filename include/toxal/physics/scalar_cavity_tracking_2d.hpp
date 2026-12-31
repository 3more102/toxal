#pragma once
#include "toxal/physics/scalar_optical_cavity_2d.hpp"
namespace toxal::optics {
struct ScalarCavityTrackingOptions2D {
    double minimum_squared_principal_overlap{0.8};
    // Absolute total assignment margin when the selected edge is forbidden.
    double minimum_assignment_margin{0.05};
    double relative_degeneracy_gap{1e-7};
    double maximum_action_residual{1e-7};
    bool reserve_terminal_guard_mode{true};
};
struct ScalarCavityTrackingModeAudit2D {
    double action_relative_residual{},eigenvalue_distance_estimate{};
};
enum class ScalarCavityBranchStatus2D { Matched, AmbiguousAssignment,
    NoCompatibleGroup, TerminalGuardGroup };
struct ScalarCavityTrackingGroup2D {
    std::vector<std::size_t> modes; // input indices, unordered within group
    ScalarCavityBranchStatus2D status{ScalarCavityBranchStatus2D::NoCompatibleGroup};
};
struct ScalarCavityTrackingCandidate2D {
    std::size_t previous_group{},current_group{};
    double minimum_squared_principal_overlap{};
    bool eligible{};
};
struct ScalarCavityTrackingMatch2D {
    std::size_t previous_group{},current_group{};
    double minimum_squared_principal_overlap{},alternative_assignment_margin{};
};
struct ScalarCavityTrackingResult2D {
    bool inputs_resolved{};
    std::vector<ScalarCavityTrackingModeAudit2D> previous_audits,current_audits;
    std::vector<ScalarCavityTrackingGroup2D> previous_groups,current_groups;
    std::vector<ScalarCavityTrackingCandidate2D> candidates;
    // All selected real edges, including ambiguous ones; only matches
    // below are accepted branch assignments.
    std::vector<ScalarCavityTrackingMatch2D> provisional_assignments;
    std::vector<ScalarCavityTrackingMatch2D> matches;
    double optimal_assignment_score{};
};
// Same declared mesh and node/cell ordering, arbitrary positive cell epsilon.
// Independently rechecks original discrete pencil and boundary coefficients;
// groups modes by adjacent residual-distance intervals and relative gap.
// Global maximum-weight one-to-one assignment over equal-dimensional groups,
// including dummy unmatched choices; a match is published only when
// forbidding it makes the optimal score sufficiently worse. Terminal guard
// group is withheld to avoid identifying a visibly truncated cluster.
// The common geometric P1 mass is not electromagnetic power. No global
// spectral-order/coverage, rigorous enclosure or physical-device claim.
[[nodiscard]] ScalarCavityTrackingResult2D track_scalar_cavity_modes_2d(
    const ScalarCavityProblem2D&,const ScalarCavityResult2D&,
    const ScalarCavityProblem2D&,const ScalarCavityResult2D&,
    const ScalarCavityTrackingOptions2D& = {});
}
