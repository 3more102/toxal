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
// Local pseudo-arclength tracing of the same normalized scalar discrete
// equations. Dense bordered Newton, intentionally bounded to 129 nodes.
// Curve coordinate metric is RMS complex field plus coefficient fraction.
struct KerrHelmholtzBranchOptions1D {
    KerrHelmholtz1DOptions bounds{};
    double initial_arclength{.05},minimum_arclength{1e-5},maximum_arclength{.12};
    unsigned maximum_points{80},maximum_attempts{200};
    bool compute_condition_estimate{false}; // numeric dense augmented infinity norm
};
enum class KerrHelmholtzBranchStatus1D {
    PointLimit,AttemptLimit,InitialPointFailed,StepUnderflow,ParameterOrConstitutiveBoundary,TangentFailure
};
enum class KerrHelmholtzBranchStepStatus1D {
    Accepted,Boundary,CorrectorLimit,LineSearchFailure,AugmentedJacobianFailure,LocalityFailure
};
struct KerrHelmholtzBranchPoint1D {
    std::vector<Complex> electric_field;
    std::vector<Complex> arclength_field_tangent;
    double fraction{},arclength_parameter_tangent{},scaled_residual{},tangent_defect{};
    double arc_constraint_defect{},predictor_correction_rms{},accepted_arclength{};
    double augmented_min_scaled_pivot{},augmented_condition_inf_estimate{}; // zero if not computed
    double maximum_field_amplitude{},maximum_relative_constitutive_shift{};
    unsigned newton_iterations{},line_search_evaluations{};
};
struct KerrHelmholtzBranchAttempt1D {
    double step{},predicted_fraction{};
    KerrHelmholtzBranchStepStatus1D status{};
};
struct KerrHelmholtzBranchResult1D {
    std::vector<KerrHelmholtzBranchPoint1D> points;
    std::vector<KerrHelmholtzBranchAttempt1D> attempts;
    KerrHelmholtzBranchStatus1D status{};
    unsigned parameter_tangent_sign_changes{}; // local observed reversals; not global branch/stability proof
};
// Tangent predictor, bordered Newton corrector with arclength orthogonality,
// finite physical-normalization bounds, local trust radius and explicit stop.
// No guarantee of crossing arbitrary folds, unique branch, time stability,
// physical bistability, or real intensity normalization.
[[nodiscard]] KerrHelmholtzBranchResult1D trace_kerr_helmholtz_branch_1d(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const double> nodes_m,std::span<const KerrHelmholtz1DCell>,
    const KerrHelmholtzBranchOptions1D& options={});
} // namespace toxal::optics
