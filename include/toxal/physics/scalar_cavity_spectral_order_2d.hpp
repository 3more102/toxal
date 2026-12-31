#pragma once
#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include <span>
namespace toxal::optics {
struct ScalarCavityInertiaOptions2D {
    std::size_t maximum_dimension{256}; // bounded dense diagnostic, not eigensolver
    double pivot_relative_tolerance{1e-12};
};
struct ScalarCavityInertia2D {
    double shift{};
    std::size_t negative{},positive{},unresolved{},one_by_one_pivots{},two_by_two_pivots{};
    double minimum_accepted_scaled_pivot{},maximum_schur_growth{};
    bool resolved{};
};
// Numerical symmetric congruence count of K-shift*M. Since M is the positive
// cavity mass matrix, negative counts correspond to discrete eigenvalues
// strictly below shift when the factorization is resolved. Near-singular
// remaining blocks are explicitly unresolved, not counted as zero eigenvalues.
// No rigorous interval arithmetic or continuum-spectrum certification.
[[nodiscard]] std::vector<ScalarCavityInertia2D> count_scalar_cavity_modes_below_2d(
    const ScalarCavityProblem2D&,std::span<const double> shifts,
    const ScalarCavityInertiaOptions2D& = {});
struct ScalarCavityOrderOptions2D {
    ScalarCavityInertiaOptions2D inertia;
    double cluster_relative_radius{1e-6};
    double maximum_action_residual{1e-7};
    double maximum_mass_orthogonality_error{1e-7};
};
struct ScalarCavityOrderGroup2D {
    std::size_t first_mode{},mode_count{};
    double lower{},upper{};
    ScalarCavityInertia2D lower_count,upper_count;
    bool ordered_complete{};
};
struct ScalarCavityOrderAudit2D {
    bool ordered_prefix{};
    bool residuals_pass{},orthogonality_pass{},boundary_pass{};
    std::vector<double> action_residuals;
    double maximum_mass_orthogonality_error{};
    std::vector<ScalarCavityOrderGroup2D> groups;
};
// Independent numerical audit of a submitted ascending low-mode prefix,
// including all members of any cluster covered by the declared relative
// radius. Missing, repeated, wrong or truncated Ritz vectors cannot pass
// merely on a converged flag. Only finite-pencil ordering is assessed.
[[nodiscard]] ScalarCavityOrderAudit2D audit_scalar_cavity_spectral_order_2d(
    const ScalarCavityProblem2D&,const ScalarCavityResult2D&,
    const ScalarCavityOrderOptions2D& = {});
}
