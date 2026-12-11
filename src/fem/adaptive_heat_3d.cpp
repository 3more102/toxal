#include "toxal/fem/adaptive_heat_3d.hpp"

#include "transient_heat_3d_internal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace toxal::fem {
namespace {

void validate_options(const AdaptiveHeat3DOptions& options) {
    if (!std::isfinite(options.start_time) ||
        !std::isfinite(options.end_time) ||
        !(options.end_time > options.start_time)) {
        throw std::invalid_argument("Adaptive 3D heat requires finite increasing times.");
    }
    if (!std::isfinite(options.initial_step) || !(options.initial_step > 0.0) ||
        !std::isfinite(options.min_step) || !(options.min_step > 0.0) ||
        !std::isfinite(options.max_step) || options.max_step < options.min_step) {
        throw std::invalid_argument("Adaptive 3D time-step bounds are invalid.");
    }
    if (!std::isfinite(options.absolute_tolerance) ||
        !(options.absolute_tolerance > 0.0) ||
        !std::isfinite(options.relative_tolerance) ||
        options.relative_tolerance < 0.0) {
        throw std::invalid_argument("Adaptive 3D tolerances are invalid.");
    }
    if (options.max_attempts == 0U) {
        throw std::invalid_argument("Adaptive 3D max_attempts must be positive.");
    }
    if (options.scheme != TransientHeat3DScheme::BackwardEuler &&
        options.scheme != TransientHeat3DScheme::CrankNicolson) {
        throw std::invalid_argument("Adaptive 3D time scheme is unsupported.");
    }
}

double normalized_step_error(
    const std::vector<double>& initial,
    const std::vector<double>& full,
    const std::vector<double>& half,
    const AdaptiveHeat3DOptions& options,
    double divisor
) {
    if (initial.empty() || full.size() != initial.size() ||
        half.size() != initial.size()) {
        throw std::invalid_argument("Adaptive 3D trial state dimensions disagree.");
    }

    long double squared = 0.0L;
    for (std::size_t i = 0; i < initial.size(); ++i) {
        const double scale = options.absolute_tolerance +
            options.relative_tolerance *
            std::max(std::abs(initial[i]), std::abs(half[i]));
        if (!(scale > 0.0) || !std::isfinite(scale)) {
            throw std::overflow_error("Adaptive 3D error scale is non-finite.");
        }
        const double difference = half[i] - full[i];
        const double error = (difference / divisor) / scale;
        if (!std::isfinite(error)) {
            throw std::overflow_error("Adaptive 3D local error is non-finite.");
        }
        squared += static_cast<long double>(error) * error;
    }
    const long double rms = std::sqrt(
        squared / static_cast<long double>(initial.size()));
    if (!std::isfinite(rms) ||
        rms > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error("Adaptive 3D RMS error overflowed.");
    }
    return static_cast<double>(rms);
}

TransientHeatStepDiagnostics3D combine_half_budgets(
    const std::vector<TransientHeatStepDiagnostics3D>& half
) {
    if (half.size() != 2U) {
        throw std::logic_error("Adaptive 3D expected two half-step budgets.");
    }
    const auto finite_sum = [](double last, double first, const char* channel) {
        const double value = last + first;
        if (!std::isfinite(value)) {
            throw std::overflow_error(
                std::string("Adaptive 3D combined ") + channel + " is non-finite.");
        }
        return value;
    };
    TransientHeatStepDiagnostics3D combined = half.back();
    const auto& first = half.front();
    combined.source_energy = finite_sum(combined.source_energy, first.source_energy, "source energy");
    combined.neumann_energy = finite_sum(combined.neumann_energy, first.neumann_energy, "Neumann energy");
    combined.robin_energy = finite_sum(combined.robin_energy, first.robin_energy, "Robin energy");
    combined.dirichlet_energy = finite_sum(combined.dirichlet_energy, first.dirichlet_energy, "Dirichlet energy");
    combined.balance_residual = finite_sum(combined.balance_residual, first.balance_residual, "balance residual");
    return combined;
}

} // namespace

AdaptiveHeat3DResult solve_adaptive_heat_3d(
    const TransientHeat3DProblem& problem,
    const AdaptiveHeat3DOptions& options
) {
    validate_options(options);

    // Static mesh/material/boundary integration is performed once for the
    // complete adaptive study, including all rejected trials.
    const auto prepared = detail::prepare_transient_heat_3d(problem, options.start_time);
    std::vector<double> state = prepared.initial_state;

    // Full and half steps have different dt-dependent matrices. Separate
    // slots retain each operator set and its exact-matrix IC(0) factor.
    detail::TransientHeat3DStepCache full_step_cache;
    detail::TransientHeat3DStepCache half_step_cache;

    AdaptiveHeat3DResult result;
    double time = options.start_time;
    double step = std::clamp(
        options.initial_step, options.min_step, options.max_step);
    const double order =
        options.scheme == TransientHeat3DScheme::BackwardEuler ? 1.0 : 2.0;

    if (options.on_step) {
        options.on_step(0U, time, state);
    }

    while (time < options.end_time) {
        if (result.attempts.size() >= options.max_attempts) {
            throw std::runtime_error("Adaptive 3D maximum attempts exceeded.");
        }
        const double requested_dt = std::min(step, options.end_time - time);
        const double next = std::min(options.end_time, time + requested_dt);
        const double midpoint = time + 0.5 * requested_dt;
        if (!(requested_dt > 0.0) || !std::isfinite(requested_dt) ||
            !std::isfinite(next) || !(time < midpoint && midpoint < next)) {
            throw std::runtime_error(
                "Adaptive 3D time cannot advance with a representable midpoint.");
        }
        const double span = next - time;
        const double left = midpoint - time;
        const double right = next - midpoint;
        const double half_dt = 0.5 * requested_dt;
        // Preserve the established equal-step arithmetic unless the absolute
        // clock rounds one of the actual intervals materially away from it.
        constexpr double relative_clock_slack =
            256.0 * std::numeric_limits<double>::epsilon();
        const bool unequal = std::abs(left - half_dt) > relative_clock_slack * half_dt ||
            std::abs(right - half_dt) > relative_clock_slack * half_dt;
        const double dt = unequal ? span : requested_dt;
        double divisor = order == 1.0 ? 1.0 : 3.0;
        if (unequal) {
            if (time + span != next || time + left != midpoint || midpoint + right != next) {
                throw std::runtime_error("Adaptive 3D cannot replay the rounded time endpoints.");
            }
            // For order p, the refined leading error coefficient scales as
            // left^(p+1)+right^(p+1); the full one scales as span^(p+1).
            const double fraction = std::pow(left / span, order + 1.0) +
                std::pow(right / span, order + 1.0);
            divisor = (1.0 - fraction) / fraction;
            if (!(divisor > 0.0) || !std::isfinite(divisor)) {
                throw std::runtime_error("Adaptive 3D cannot compare the rounded time intervals.");
            }
        }

        TransientHeat3DOptions fixed;
        fixed.scheme = options.scheme;
        fixed.start_time = time;
        fixed.time_step = dt;
        fixed.steps = 1U;
        fixed.solver_options = options.solver_options;
        fixed.retain_step_solutions = false;
        const auto full = detail::solve_prepared_transient_heat_3d(
            prepared, fixed, state, full_step_cache);
        if (options.release_full_trial_cache) {
            full_step_cache.discard_operator_slot();
            full_step_cache.cached_cg.release_cached_factor();
        }

        auto half = [&] {
            if (!unequal) {
                fixed.time_step = half_dt;
                fixed.steps = 2U;
                return detail::solve_prepared_transient_heat_3d(
                    prepared, fixed, state, half_step_cache);
            }
            fixed.time_step = left;
            auto first = detail::solve_prepared_transient_heat_3d(
                prepared, fixed, state, half_step_cache);
            fixed.start_time = midpoint;
            fixed.time_step = right;
            auto second = detail::solve_prepared_transient_heat_3d(
                prepared, fixed, first.temperature, half_step_cache);
            second.diagnostics.insert(second.diagnostics.begin(), first.diagnostics.front());
            second.linear_solvers.insert(
                second.linear_solvers.begin(), std::move(first.linear_solvers.front()));
            return second;
        }();
        if (options.release_half_trial_cache_after_pair) {
            half_step_cache.discard_operator_slot();
            half_step_cache.cached_cg.release_cached_factor();
        }

        const double error = normalized_step_error(
            state, full.temperature, half.temperature, options, divisor);
        const bool accepted = error <= 1.0;
        result.attempts.push_back({time, dt, error, accepted});

        if (accepted) {
            // The final state and callback are not committed if the finite
            // substep ledgers cannot be combined into one finite interval.
            const auto diagnostic = combine_half_budgets(half.diagnostics);
            state = std::move(half.temperature);
            result.diagnostics.push_back(diagnostic);
            for (auto& solver : half.linear_solvers) {
                result.substep_solvers.push_back(std::move(solver));
            }
            ++result.accepted_steps;
            time = next;
            if (options.on_step) {
                options.on_step(result.accepted_steps, time, state);
            }
        } else {
            ++result.rejected_steps;
            if (dt <= options.min_step) {
                throw std::runtime_error(
                    "Adaptive 3D error exceeds tolerance at minimum time step.");
            }
        }

        const double bounded_error = std::max(error, 1.0e-14);
        const double proposed_factor =
            0.9 * std::pow(bounded_error, -1.0 / (order + 1.0));
        const double factor =
            std::clamp(proposed_factor, 0.2, accepted ? 4.0 : 0.9);
        step = std::clamp(dt * factor, options.min_step, options.max_step);
    }

    result.full_step_operator_builds = full_step_cache.operator_builds;
    result.half_step_operator_builds = half_step_cache.operator_builds;
    result.full_step_ic0_factor_builds =
        full_step_cache.cached_cg.factor_builds();
    result.half_step_ic0_factor_builds =
        half_step_cache.cached_cg.factor_builds();
    result.temperature = std::move(state);
    result.final_time = time;
    return result;
}

} // namespace toxal::fem
