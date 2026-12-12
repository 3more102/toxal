#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include "nonlinear_heat_step_3d_internal.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace toxal::fem {
std::optional<NonlinearHeatControllerAdvance3D> advance_adaptive_nonlinear_heat_3d(
    const TransientHeat3DProblem& problem, const NonlinearHeatMaterial3D& material,
    const NonlinearHeatControllerOptions3D& options, NonlinearHeatControllerState3D& state
) {
    if (!std::isfinite(state.time) || state.time < 0 ||
        !std::isfinite(options.end_time) || state.time > options.end_time ||
        !std::isfinite(state.next_step) || !(state.next_step > 0) ||
        !std::isfinite(options.min_step) || !(options.min_step > 0) ||
        !std::isfinite(options.max_step) || options.max_step < options.min_step ||
        !std::isfinite(options.tolerance_kelvin) || !(options.tolerance_kelvin > 0) ||
        options.max_attempts == 0 ||
        state.accepted_steps > options.max_attempts ||
        state.rejected_steps > options.max_attempts - state.accepted_steps ||
        state.temperature.empty() || state.temperature.size() != problem.diffusion.mesh.nodes.size() ||
        !std::all_of(state.temperature.begin(),state.temperature.end(),[](double t){return std::isfinite(t);})) {
        throw std::invalid_argument("Invalid adaptive nonlinear heat controller state or options.");
    }
    if (state.time == options.end_time) return std::nullopt;

    auto step = options.step_options;
    step.start_time = state.time;
    const double remaining = options.end_time - state.time;
    double width = std::min(remaining,std::clamp(state.next_step,options.min_step,options.max_step));
    const auto prior = state.accepted_steps + state.rejected_steps;
    NonlinearHeatControllerAdvance3D record;
    while (record.attempts.size() < options.max_attempts - prior) {
        step.time_step = width;
        auto trial = detail::try_adaptive_nonlinear_heat_from_field_3d(
            problem, state.temperature, material, options.tolerance_kelvin, step);
        record.attempts.push_back({width,trial.status,trial.estimated_error_kelvin});
        if (trial.status == NonlinearHeatAdaptiveStatus3D::Accepted) {
            if (!(trial.time > state.time) || trial.time > options.end_time ||
                (width == remaining && trial.time != options.end_time)) {
                throw std::runtime_error("Adaptive nonlinear heat step cannot reach the requested endpoint.");
            }
            record.accepted_half_budgets = {*trial.first_half->frozen_diagnostics,
                                             *trial.second_half->frozen_diagnostics};
            record.accepted_half_storage_audits = {trial.first_half->physical_storage_audit,
                                                    trial.second_half->physical_storage_audit};
            state.temperature = std::move(trial.second_half->temperature);
            state.time = trial.time;
            state.next_step = std::clamp(trial.suggested_time_step,options.min_step,options.max_step);
            ++state.accepted_steps;
            state.rejected_steps += record.attempts.size() - 1;
            return record;
        }
        const double next = std::max(options.min_step,trial.suggested_time_step);
        if (!(next < width)) {
            throw std::runtime_error("Adaptive nonlinear heat tolerance was not met at the minimum step.");
        }
        width = next;
    }
    throw std::runtime_error("Adaptive nonlinear heat attempt budget exhausted.");
}
} // namespace toxal::fem
