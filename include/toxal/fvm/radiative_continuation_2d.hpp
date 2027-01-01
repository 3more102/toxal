#pragma once

#include "toxal/fvm/steady_heat_2d.hpp"

namespace toxal::fvm {

// Uniform per-side load values at a continuation endpoint. The spatial
// problem supplies fixed dimensions, conductivity, boundary kinds and
// linear film coefficients only (empty source and callbacks). Nonlinear
// side presence must be the same at both endpoints; those sides use
// empty base OutwardFlux and zero linear values. Empty source means zero.
struct RadiativeContinuationLoad2D {
    std::vector<double> source_W_m3;
    std::array<double,4> linear_boundary_values{};
    std::array<std::optional<ConvectionRadiationBoundary2D>,4> nonlinear_sides;
};
struct RadiativeContinuationOptions2D {
    RadiativeSteadyHeat2DOptions corrector;
    double initial_step{.25},minimum_step{1e-4},maximum_step{.5};
    double growth_factor{1.5},shrink_factor{.5};
    double absolute_predictor_tolerance_K{5.},relative_predictor_tolerance{.005};
    bool use_secant_predictor{true},retry_with_warm_start{true};
    std::size_t maximum_native_attempts{256};
    // Optional diagnostic retention; reserve no more than this many
    // cell temperatures across all potential accepted states.
    bool retain_accepted_temperatures{};
    std::size_t maximum_retained_temperature_values{2000000};
};
enum class RadiativeContinuationStatus2D {TargetReached,StartFailure,AttemptBudget,StepResolutionLimit};
enum class RadiativeContinuationPredictor2D {Initial,Warm,Secant,WarmFallback};
enum class RadiativeContinuationDecision2D {Accepted,DirectFailure,PredictionDefectRejected};
struct RadiativeContinuationAttempt2D {
    double lambda{},step{};
    RadiativeContinuationPredictor2D predictor{RadiativeContinuationPredictor2D::Initial};
    RadiativeContinuationDecision2D decision{RadiativeContinuationDecision2D::DirectFailure};
    RadiativeSteadyHeat2DStatus solver_status{RadiativeSteadyHeat2DStatus::NewtonLimit};
    bool secant_out_of_range{};
    std::optional<double> corrected_prediction_defect_K,prediction_limit_K,last_cell_residual_W,last_residual_limit_W;
    std::size_t corrector_history_rows{},linear_iterations{};
    std::string diagnostic;
};
struct RadiativeContinuationAccepted2D {
    double lambda{},generated_heat_W{},outward_heat_W{},signed_balance_defect_W{},maximum_cell_residual_W{},cell_residual_limit_W{};
    double maximum_surface_balance_defect_W{};
    // Empty unless optional retention was requested.
    std::vector<double> temperature_K;
};
struct RadiativeContinuationResult2D {
    RadiativeContinuationStatus2D status{RadiativeContinuationStatus2D::StartFailure};
    std::vector<RadiativeContinuationAttempt2D> attempts;
    std::vector<RadiativeContinuationAccepted2D> accepted;
    // An incomplete run may retain a qualified solution only for its
    // explicitly identified last accepted load, NEVER for target lambda=1.
    std::optional<double> last_accepted_lambda;
    std::optional<RadiativeSteadyHeat2DResult> last_accepted_solution;
};
// Transactional bounded load continuation. Interpolates declared endpoint
// source, side values and nonlinear coefficients at lambda in [0,1].
// Uses actual radiative steady solver as corrector. A converged corrector
// can still be rejected by the explicit predictor-defect policy; no trial
// state replaces the accepted state until both conditions pass. The defect
// is path-step control, not an estimate of continuum or physical error.
// No guarantee to reach target within finite budgets or declared range.
[[nodiscard]] RadiativeContinuationResult2D continue_radiative_steady_heat_2d(
    const SteadyHeat2DProblem& spatial,const RadiativeContinuationLoad2D& start,
    const RadiativeContinuationLoad2D& target,std::span<const double> initial_temperature_K,
    const RadiativeContinuationOptions2D& ={});

} // namespace toxal::fvm
