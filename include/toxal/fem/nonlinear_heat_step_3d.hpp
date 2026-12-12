#pragma once

#include "toxal/fem/transient_heat_3d.hpp"

#include <array>
#include <functional>
#include <optional>

namespace toxal::fem {

// Frozen-material Picard step. The full SPD conductivity tensor can change
// shape as well as scale. Sampling is controlled by the step options.
// enthalpy_secant(T0,T1) must return (H(T1)-H(T0))/(T1-T0), including the
// positive limit dH/dT when T1==T0. Use a cancellation-free expression.
struct NonlinearHeatMaterial3D {
    std::function<SymmetricTensor3D(double)> conductivity;
    std::function<double(double,double)> enthalpy_secant;
    // Optional constitutive certificate: for this cell's old/iterate P1
    // fields, the secant is affine over the entire tetrahedron. Return
    // the four positive nodal secants or nullopt to use interior sampling.
    // Only supply this if the same law backs enthalpy_secant.
    using CellTemperatures = std::array<double, 4>;
    std::function<std::optional<CellTemperatures>(const CellTemperatures&, const CellTemperatures&)>
        certified_affine_secants{};
};

enum class NonlinearHeatAuditQuadrature3D { Gauss5, Gauss8 };
enum class NonlinearHeatConductivityQuadrature3D { Centroid, DegreeTwo };

struct NonlinearHeatStep3DOptions {
    double start_time{0.0};
    double time_step{0.1};
    std::size_t max_iterations{40};
    double relaxation{1.0};
    double absolute_tolerance_kelvin{1e-9};
    double relative_tolerance{0.0};
    linalg::SolverOptions solver_options{};
    // This is the inner frozen-capacity budget, not an independent H check.
    std::optional<double> max_abs_balance_joules;
    // Independently integrate the enthalpy change of the returned P1 fields.
    // Opt-in only: the audit makes extra constitutive callback evaluations.
    bool audit_physical_storage{false};
    // Also enables the audit. Applies to the absolute storage-versus-load
    // balance; exceeding it throws before returning a temperature or ledger.
    std::optional<double> max_abs_physical_balance_joules;
    // Opt in to positive interior quadrature of the secant in the
    // consistent mass matrix instead of nodal secant interpolation.
    bool integrate_enthalpy_capacity{false};
    // Used only when storage auditing or its limit is enabled. Gauss8
    // samples different interior points from the mass assembly; it costs
    // more and is still an approximation for general or tabulated laws.
    NonlinearHeatAuditQuadrature3D audit_quadrature{NonlinearHeatAuditQuadrature3D::Gauss5};
    // Collect wall-clock stage durations in the returned result. Default off.
    bool collect_timings{false};
    // Optional analytical cell moments where the material certifies an
    // affine spatial secant; crossed/uncertified cells still use Gauss5.
    bool use_certified_affine_capacity{false};
    // P1 stiffness uses one cell-averaged tensor. Centroid retains the
    // original sampling; DegreeTwo uses four positive interior samples and
    // exactly averages conductivity quadratic in the P1 temperature.
    NonlinearHeatConductivityQuadrature3D conductivity_quadrature{
        NonlinearHeatConductivityQuadrature3D::Centroid};
};

struct NonlinearHeatStepTimings3D {
    double total_seconds{};
    double frozen_material_seconds{}; // Nodal secants and cell conductivity only.
    double inner_seconds{}; // All frozen linear steps, including matrix assembly.
    double inner_linear_solve_seconds{}; // Subset of inner_seconds; includes preconditioning.
    double physical_audit_seconds{};
    // Nested prep timings: prep is part of inner; sampled capacity is part
    // of the volume loop. CSR finalization excludes the capacity row sum.
    double inner_preparation_seconds{};
    double preparation_volume_seconds{};
    double preparation_sampled_capacity_seconds{};
    double preparation_csr_finalization_seconds{};
    std::size_t preparation_affine_capacity_cells{};
    std::size_t preparation_interior_capacity_cells{};
};

struct NonlinearHeatStorageAudit3D {
    double enthalpy_change_joules{};
    double balance_residual_joules{}; // Enthalpy change minus discrete energy inputs.
};

class NonlinearHeatPhysicalBalanceLimitExceeded : public std::runtime_error {
public:
    NonlinearHeatPhysicalBalanceLimitExceeded(
        double time, NonlinearHeatStorageAudit3D audit, double limit);
    [[nodiscard]] double time() const noexcept { return time_; }
    [[nodiscard]] NonlinearHeatStorageAudit3D audit() const noexcept { return audit_; }
    [[nodiscard]] double limit_joules() const noexcept { return limit_; }

private:
    double time_;
    NonlinearHeatStorageAudit3D audit_;
    double limit_;
};

struct NonlinearHeatStep3DResult {
    std::vector<double> temperature;
    double time{};
    std::size_t iterations{};
    double max_fixed_point_defect_kelvin{};
    bool converged{};
    // Only populated on convergence. Its heat_content is the linearized
    // coefficient-weighted temperature, NOT the absolute physical H(T).
    std::optional<TransientHeatStepDiagnostics3D> frozen_diagnostics;
    // On convergence and when enabled; estimates physical storage by
    // quadrature. This is not a bound on quadrature error or wall flux error.
    std::optional<NonlinearHeatStorageAudit3D> physical_storage_audit;
    // Also available on iteration limit. No timings are published on exceptions.
    std::optional<NonlinearHeatStepTimings3D> timings;
};

// One backward-Euler step. base supplies mesh, boundary and source data;
// leave every base capacity/conductivity representation empty. Its old
// temperature must already satisfy the exact start-time Dirichlet data.
// By default the secant is interpolated by P1 from nodal samples, exact for
// quadratic H in the P1 temperature. Optionally sample constitutive storage
// inside each cell and integrate it by a higher-order quadrature rule. On an
// iteration limit returns the unchanged old temperature/time and no budget.
// Invalid inputs, callback errors, and failed inner solves throw.
[[nodiscard]] NonlinearHeatStep3DResult solve_nonlinear_heat_step_3d(
    const TransientHeat3DProblem& base, const NonlinearHeatMaterial3D& material,
    const NonlinearHeatStep3DOptions& options = {});

enum class NonlinearHeatAdaptiveStatus3D {
    Accepted,
    TemporalError,
    NonlinearIterationLimit,
};

struct NonlinearHeatAdaptiveTrial3D {
    NonlinearHeatAdaptiveStatus3D status{};
    double time{};
    double suggested_time_step{};
    std::optional<double> estimated_error_kelvin;
    // Published only together on acceptance. The full step is never retained.
    std::optional<NonlinearHeatStep3DResult> first_half;
    std::optional<NonlinearHeatStep3DResult> second_half;
};

// Compare one backward-Euler step against two half steps in the nodal max
// norm. Accept the finer result, without extrapolating it. Both accepted
// half-step budgets are available; on rejection the input field is unchanged
// and time equals options.start_time. The caller clips subsequent proposals
// to its horizon and enforces application-specific minimum/maximum steps.
// Boundary/material callbacks must be deterministic and safe to evaluate on
// rejected trials. Invalid data or failed inner linear solves still throw.
[[nodiscard]] NonlinearHeatAdaptiveTrial3D try_adaptive_nonlinear_heat_step_3d(
    const TransientHeat3DProblem& base, const NonlinearHeatMaterial3D& material,
    double absolute_error_tolerance_kelvin,
    const NonlinearHeatStep3DOptions& options = {});

} // namespace toxal::fem
