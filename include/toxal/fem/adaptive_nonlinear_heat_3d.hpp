#pragma once

#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <array>
#include <optional>
#include <vector>

namespace toxal::fem {

struct NonlinearHeatControllerOptions3D {
    double end_time{1.0};
    double min_step{1e-6};
    double max_step{0.25};
    double tolerance_kelvin{1e-4};
    std::size_t max_attempts{10000};
    // The controller supplies start_time and time_step on every attempt.
    NonlinearHeatStep3DOptions step_options{};
};

// Sufficient state to continue the controller in memory with the same problem,
// material, options and horizon. Copies are independent. The IO layer can
// persist this state using the adaptive thermal checkpoint envelope.
struct NonlinearHeatControllerState3D {
    double time{};
    double next_step{0.1};
    std::vector<double> temperature;
    std::size_t accepted_steps{};
    std::size_t rejected_steps{};
};

struct NonlinearHeatControllerAttempt3D {
    double width{};
    NonlinearHeatAdaptiveStatus3D status{};
    std::optional<double> estimated_error_kelvin;
};

struct NonlinearHeatControllerAdvance3D {
    // Rejected attempts have no field or energy data.
    std::vector<NonlinearHeatControllerAttempt3D> attempts;
    std::array<TransientHeatStepDiagnostics3D,2> accepted_half_budgets;
    std::array<std::optional<NonlinearHeatStorageAudit3D>,2> accepted_half_storage_audits{};
};

// Advance to the next accepted macro step (or return nullopt at the horizon).
// State, not problem.initial_temperature, owns the accepted temperatures.
// Only the finer trial is committed. If the attempt budget/minimum width is
// exhausted or the solver throws, state is unchanged. Final clipped steps may
// be shorter than min_step but cannot be retried below min_step.
[[nodiscard]] std::optional<NonlinearHeatControllerAdvance3D> advance_adaptive_nonlinear_heat_3d(
    const TransientHeat3DProblem& problem, const NonlinearHeatMaterial3D& material,
    const NonlinearHeatControllerOptions3D& options, NonlinearHeatControllerState3D& state);

} // namespace toxal::fem
