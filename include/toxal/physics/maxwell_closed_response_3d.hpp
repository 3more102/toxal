#pragma once
#include "toxal/physics/maxwell_cavity_3d.hpp"
#include "toxal/physics/maxwell_power_audit_3d.hpp"
namespace toxal::physics {
struct ClosedMaxwellResponsePoint3D {
    double vacuum_wavenumber;
    double loss_tangent; // strictly positive homogeneous tangent, real cell epsilon may vary
};
struct ClosedMaxwellResponseResult3D {
    MaxwellSolution3D field;
    MaxwellPowerAudit3D power;
    double original_relative_residual; // ||b-Ax||_2 / ||b||_2, reduced original complex pencil
    double minimum_complex_diagonal_magnitude;
    double maximum_complex_diagonal_magnitude;
    double mass_loss_coefficient; // tau*k0^2: -Im(x^H A x) = coefficient*x^H M x
    bool converged_original; // original equation, not just the scaled iteration
};
// Prepared passive closed mathematical cavity, full exterior homogeneous PEC,
// real positive isotropic material parameters held fixed in owned mesh/model.
// Reuses native Nedelec stiffness/mass assembly across frequencies.
// Uniform strictly positive loss tangent (eps=eps_real*(1+i*tau)); not a
// dispersive material or open-boundary model. Input weak loads in the exposed
// full-edge order, PEC entries ignored in the reduced equations.
struct ClosedMaxwellErrorBoundOptions3D {
    // Optional finite-budget mass inverse approximation; zero is diagonal-only.
    std::size_t maximum_mass_cg_steps{0};
};
struct ClosedMaxwellErrorBound3D {
    double residual_euclidean{};
    double residual_mass_dual_upper_diagonal{};
    double residual_mass_dual_lower{};
    double residual_mass_dual_upper{};
    double minimum_mass_diagonal_lower{};
    double coefficient_error_upper{};
    double weighted_electric_l2_error_upper{}; // sqrt(e^H M e)
    double weighted_curl_plus_mass_error_upper{}; // sqrt(e^H (K+k0^2 M)e)
    std::size_t real_mass_iterations{},imag_mass_iterations{};
};
// A posteriori bounds for the exact-arithmetic discrete PEC Galerkin
// equation, not continuum or directed-rounding certification. Optional
// CG need not converge: the mass-dual remainder is explicitly bounded.
class ClosedMaxwellResponse3D {
public:
    ClosedMaxwellResponse3D(fem::TetrahedralMesh3D mesh,
                           std::vector<MaxwellCellMaterial3D> lossless_material);
    [[nodiscard]] const MaxwellCavityMatrices3D& matrices() const noexcept {return matrices_;}
    [[nodiscard]] const fem::TetrahedralMesh3D& mesh() const noexcept {return mesh_;}
    // Complex diagonal left scaling is performed in paired real coordinates.
    // Internal GMRES uses no additional preconditioner; original residual
    // and physical cell loss are audited against the unscaled operator.
    [[nodiscard]] ClosedMaxwellResponseResult3D solve(
        const ClosedMaxwellResponsePoint3D& point,
        std::span<const std::complex<double>> edge_load,
        const linalg::GmresOptions& options={}) const;
    [[nodiscard]] ClosedMaxwellErrorBound3D audit_error_bound(
        const ClosedMaxwellResponsePoint3D&,std::span<const std::complex<double>> edge_load,
        std::span<const std::complex<double>> trial_edge_field,
        const ClosedMaxwellErrorBoundOptions3D& options={}) const;
private:
    fem::TetrahedralMesh3D mesh_;
    std::vector<MaxwellCellMaterial3D> materials_;
    MaxwellCavityMatrices3D matrices_;
};
}
