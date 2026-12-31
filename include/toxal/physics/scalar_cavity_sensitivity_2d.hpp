#pragma once
#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"
namespace toxal::optics {
enum class ScalarCavitySensitivityStatus2D { SeparatedMode,ClusterOnly,UnresolvedSpectrum };
struct ScalarCavitySensitivityOptions2D {
    double relative_cluster_gap{1e-3};
    double maximum_original_residual{1e-9};
    double maximum_mass_orthogonality_error{1e-8};
    linalg::SymmetricEigenOptions eigen{};
};
struct ScalarCavitySensitivity2D {
    ScalarCavitySensitivityStatus2D status{ScalarCavitySensitivityStatus2D::UnresolvedSpectrum};
    std::vector<std::size_t> free_nodes,cluster_mode_indices;
    std::vector<double> scaled_eigenvalues;
    double centroid_scaled_eigenvalue{},centroid_derivative{};
    std::optional<double> separated_scaled_eigenvalue_derivative;
    std::optional<double> separated_frequency_derivative_hz;
    // Full-node mode and gauge-normalized derivative only for singleton.
    std::vector<double> separated_field,separated_field_derivative;
    // Free-node row-major coordinate projector P=U U^T M and dP/dp.
    // The coordinate operator is not generally Euclidean symmetric.
    std::vector<double> projector,projector_derivative;
    double minimum_external_relative_gap{}; // zero for full-space group
    double maximum_original_residual{},mass_orthogonality_error{};
    double projector_derivative_identity_defect{};
    double separated_derivative_residual{},normalization_derivative_defect{};
};
// Sensitivity at declared current parameter: fixed geometry and K, signed
// cell d(epsilon_r)/dp. Complete bounded dense reference spectrum (<=256
// free DOFs), group near-degenerate adjacent modes and abstain from individual
// derivatives inside a group. Numerical gap/residual diagnostics, not a
// certified spectral enclosure or arbitrary physical material perturbation.
[[nodiscard]] ScalarCavitySensitivity2D scalar_optical_cavity_sensitivity_2d(
    const ScalarCavityProblem2D&,std::span<const double> cell_permittivity_derivative,
    std::size_t selected_mode,const ScalarCavitySensitivityOptions2D& options={});
} // namespace toxal::optics
