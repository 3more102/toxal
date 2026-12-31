#pragma once
#include "toxal/physics/optical_helmholtz_1d.hpp"

namespace toxal::optics {
// Scalar normalized E (incident amplitude 1), real positive linear
// permittivity and nonnegative *effective* Kerr coefficient per cell.
// eps(E)=eps_linear + kerr*|E|^2. kerr includes the unspecified incident
// intensity normalization; no physical high-field conversion is inferred.
struct KerrHelmholtz1DCell {
    double linear_relative_permittivity{};
    double effective_kerr{};
};
struct KerrHelmholtz1DOptions {
    double scaled_residual_tolerance{1e-9};
    double max_field_amplitude{4.};
    double max_relative_constitutive_shift{.5};
    double initial_increment{.25},minimum_increment{1e-4};
    unsigned max_continuation_attempts{64},max_newton_iterations{20},max_line_search_steps{16};
};
enum class KerrHelmholtz1DStatus {
    Converged,LinearBoundExceeded,LinearResidualExceeded,ContinuationLimit,IncrementUnderflow
};
enum class KerrHelmholtz1DStageStatus {
    Converged,ConstitutiveBound,NewtonIterationLimit,LineSearchFailed,SingularJacobian
};
struct KerrHelmholtz1DStage {
    double attempted_fraction{},initial_residual{},final_residual{};
    unsigned newton_iterations{},line_search_evaluations{};
    KerrHelmholtz1DStageStatus status{};
};
struct KerrHelmholtz1DResult {
    // Last accepted field, not a target answer unless status==Converged.
    std::vector<Complex> electric_field;
    double accepted_fraction{};
    KerrHelmholtz1DStatus status{};
    double scaled_residual{};
    double reflectance{},transmittance{},power_balance_residual{};
    double maximum_field_amplitude{},maximum_relative_constitutive_shift{};
    std::vector<KerrHelmholtz1DStage> attempts;
    [[nodiscard]] bool converged()const noexcept {return status==KerrHelmholtz1DStatus::Converged;}
};
// Continuous P1 on ordered SI mesh, nondimensionalized by k0. Exact
// three-point Gauss integration of the cubic Galerkin term and its real
// 2x2 Newton blocks. Outgoing boundary conditions at first/last mesh
// nodes. Start from existing linear solver and continue the coefficient
// fraction to one. Returns explicit last-accepted partial result on
// bounded Newton/continuation failure. No multiple-branch or stability
// claim, time dynamics, lossy/anisotropic materials or vector optics.
[[nodiscard]] KerrHelmholtz1DResult solve_kerr_helmholtz_1d(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const double> nodes_m,std::span<const KerrHelmholtz1DCell>,
    const KerrHelmholtz1DOptions& options={});
} // namespace toxal::optics
