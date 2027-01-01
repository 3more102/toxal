#pragma once
#include "toxal/linalg/csr_matrix.hpp"
namespace toxal::linalg {
enum class GoalCertificateStatus { Certified, CoercivityUnverified, ArithmeticRange };
struct GoalCertificate {
    GoalCertificateStatus status{GoalCertificateStatus::CoercivityUnverified};
    // Bounds are usable only when status==Certified.
    double lower{},upper{},correction_lower{},correction_upper{},error_radius{};
    double minimum_diagonal_lower{},primal_weighted_norm_upper{},dual_weighted_norm_upper{};
};
// Certify c^T A^{-1} b for represented symmetric A, from arbitrary primal x
// and dual z. Positive comparison weights w supply D<=A:
// D_ii <= (A_ii*w_i-sum_{j!=i}|A_ij|*w_j)/w_i.
// Requires strict positive D, finite inputs, IEEE nearest/gradual underflow.
// No assertion about continuum or unrepresented coefficients.
// Empty weights mean all ones. Invalid dimensions/symmetry/weights throw;
// failed coercivity and finite arithmetic range abstain without endpoints.
[[nodiscard]] GoalCertificate certify_csr_goal(
    const CsrMatrix&,std::span<const double> b,std::span<const double> c,
    std::span<const double> x,std::span<const double> z,
    std::span<const double> weights={});
}
