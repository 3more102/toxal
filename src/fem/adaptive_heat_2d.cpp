#include "toxal/fem/adaptive_heat_2d.hpp"

#include "transient_heat_2d_internal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fem {
namespace {

void validate_options(const AdaptiveHeat2DOptions& options) {
    if (!std::isfinite(options.start_time) || !std::isfinite(options.end_time) ||
        options.end_time <= options.start_time) {
        throw std::invalid_argument("Adaptive heat needs finite increasing start/end times.");
    }
    if (!std::isfinite(options.initial_step) || options.initial_step <= 0.0 ||
        !std::isfinite(options.min_step) || options.min_step <= 0.0 ||
        !std::isfinite(options.max_step) || options.max_step < options.min_step) {
        throw std::invalid_argument("Adaptive time-step bounds must be finite, positive and ordered.");
    }
    if (!std::isfinite(options.absolute_tolerance) ||
        options.absolute_tolerance <= 0.0 ||
        !std::isfinite(options.relative_tolerance) ||
        options.relative_tolerance < 0.0) {
        throw std::invalid_argument("Adaptive absolute tolerance must be positive; relative tolerance nonnegative.");
    }
    if (options.max_attempts == 0U) {
        throw std::invalid_argument("Adaptive maximum attempts must be positive.");
    }
    if (options.scheme != TransientTimeScheme::BackwardEuler &&
        options.scheme != TransientTimeScheme::CrankNicolson) {
        throw std::invalid_argument("Adaptive thermal time scheme is unsupported.");
    }
}

[[nodiscard]] double normalized_step_error(
    const std::vector<double>& initial,
    const std::vector<double>& full,
    const std::vector<double>& half,
    const AdaptiveHeat2DOptions& options,
    double divisor
) {
    if (full.size() != half.size() || full.size() != initial.size() ||
        initial.empty()) {
        throw std::invalid_argument("Adaptive trial field dimension mismatch.");
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < full.size(); ++i) {
        const double scale = options.absolute_tolerance +
            options.relative_tolerance * std::max(
                std::abs(initial[i]), std::abs(half[i])
            );
        const double error = ((half[i] - full[i]) / divisor) / scale;
        if (!std::isfinite(error)) {
            throw std::overflow_error("Adaptive local truncation error is non-finite.");
        }
        sum += error * error;
        if (!std::isfinite(sum)) {
            throw std::overflow_error("Adaptive squared error accumulation overflowed.");
        }
    }
    return std::sqrt(sum / static_cast<double>(full.size()));
}

[[nodiscard]] TransientHeatStepDiagnostics2D combine_half_budgets(
    const std::vector<TransientHeatStepDiagnostics2D>& half
) {
    if (half.size() != 2U) {
        throw std::logic_error("Adaptive heat expected exactly two half-step budgets.");
    }
    TransientHeatStepDiagnostics2D diagnostic = half.back();
    diagnostic.source_energy += half.front().source_energy;
    diagnostic.neumann_energy += half.front().neumann_energy;
    diagnostic.robin_energy += half.front().robin_energy;
    diagnostic.dirichlet_energy += half.front().dirichlet_energy;
    diagnostic.balance_residual += half.front().balance_residual;
    return diagnostic;
}

} // namespace

AdaptiveHeat2DResult solve_adaptive_heat_2d(
    const TransientHeat2DProblem& problem,
    const AdaptiveHeat2DOptions& options
) {
    validate_options(options);

    const H1FunctionSpace2D space(problem.mesh, options.order);
    // Material matrices, DOF boundary topology and capacity weights are
    // prepared once. Time-dependent source and boundary data remain evaluated
    // at each required physical time level by the prepared step solver.
    std::vector<double> state = detail::initial_heat_state(problem, space);
    const auto prepared = detail::prepare_transient_heat_2d(problem, space);
    detail::TransientHeat2DStepCache full_step_cache;
    detail::TransientHeat2DStepCache half_step_cache;

    AdaptiveHeat2DResult result;
    double time = options.start_time;
    double step = std::clamp(
        options.initial_step, options.min_step, options.max_step
    );
    const double order =
        options.scheme == TransientTimeScheme::BackwardEuler ? 1.0 : 2.0;

    while (time < options.end_time) {
        if (result.attempts.size() >= options.max_attempts) {
            throw std::runtime_error("Adaptive heat maximum step attempts exhausted.");
        }
        const double requested = std::min(step, options.end_time - time);
        const double next = std::min(options.end_time, time + requested);
        const double half_dt = 0.5 * requested;
        const double midpoint = time + half_dt;
        if (!(requested > 0.0) || !std::isfinite(requested) ||
            !std::isfinite(next) || !(time < midpoint && midpoint < next)) {
            throw std::runtime_error(
                "Adaptive 2D time cannot advance with a representable midpoint.");
        }

        const double span = next - time;
        const double left = midpoint - time;
        const double right = next - midpoint;
        // Match adaptive 3D: keep the established equal-step arithmetic for
        // ordinary roundoff, but use physical widths for materially rounded clocks.
        constexpr double slack = 256.0 * std::numeric_limits<double>::epsilon();
        const bool rounded = time + requested != next ||
            std::abs(left - half_dt) > slack * half_dt ||
            std::abs(right - half_dt) > slack * half_dt;
        const double dt = rounded ? span : requested;
        double divisor = order == 1.0 ? 1.0 : 3.0;
        if (rounded) {
            if (!std::isfinite(span) || time + span != next ||
                time + left != midpoint || midpoint + right != next) {
                throw std::runtime_error("Adaptive 2D cannot replay the rounded time endpoints.");
            }
            // Leading local errors of order p scale with interval^(p+1).
            const double fraction = std::pow(left / span, order + 1.0) +
                std::pow(right / span, order + 1.0);
            divisor = (1.0 - fraction) / fraction;
            if (!(divisor > 0.0) || !std::isfinite(divisor)) {
                throw std::runtime_error("Adaptive 2D cannot compare the rounded time intervals.");
            }
        }

        TransientHeat2DOptions fixed;
        fixed.order = options.order;
        fixed.scheme = options.scheme;
        fixed.start_time = time;
        fixed.time_step = dt;
        fixed.steps = 1U;
        fixed.solver_options = options.solver_options;
        const TransientHeat2DResult full =
            detail::solve_prepared_transient_heat_2d(
                problem, space, prepared, fixed, state, full_step_cache
            );

        auto half = [&] {
            if (!rounded) {
                fixed.time_step = half_dt;
                fixed.steps = 2U;
                return detail::solve_prepared_transient_heat_2d(
                    problem, space, prepared, fixed, state, half_step_cache
                );
            }
            fixed.time_step = left;
            auto first = detail::solve_prepared_transient_heat_2d(
                problem, space, prepared, fixed, state, half_step_cache
            );
            fixed.start_time = midpoint;
            fixed.time_step = right;
            auto second = detail::solve_prepared_transient_heat_2d(
                problem, space, prepared, fixed, first.temperature, half_step_cache
            );
            second.diagnostics.insert(second.diagnostics.begin(), first.diagnostics.front());
            second.linear_solvers.insert(
                second.linear_solvers.begin(), std::move(first.linear_solvers.front()));
            return second;
        }();

        const double error = normalized_step_error(
            state, full.temperature, half.temperature, options, divisor
        );
        const bool accepted = error <= 1.0;
        result.attempts.push_back({time, dt, error, accepted});

        if (accepted) {
            // Preserve accepted DOFs and two substep diagnostics from the
            // accurate two-half-step trial. Rejected trials have no side effects.
            state = std::move(half.temperature);
            result.diagnostics.push_back(
                combine_half_budgets(half.diagnostics)
            );
            for (auto& solver : half.linear_solvers) {
                result.substep_solvers.push_back(std::move(solver));
            }
            ++result.accepted_steps;
            time = next;
        } else {
            ++result.rejected_steps;
            if (dt <= options.min_step) {
                throw std::runtime_error(
                    "Adaptive thermal error exceeds tolerance at minimum time step."
                );
            }
        }

        const double bounded_error = std::max(error, 1.0e-14);
        double factor = 0.9 * std::pow(bounded_error, -1.0 / (order + 1.0));
        factor = std::clamp(factor, 0.2, accepted ? 4.0 : 0.9);
        step = std::clamp(dt * factor, options.min_step, options.max_step);
    }

    result.full_step_base_operator_builds = full_step_cache.base_operator_builds;
    result.half_step_base_operator_builds = half_step_cache.base_operator_builds;
    result.full_step_ic0_factor_builds =
        full_step_cache.cached_cg.factor_builds();
    result.half_step_ic0_factor_builds =
        half_step_cache.cached_cg.factor_builds();
    result.temperature = std::move(state);
    result.final_time = time;
    return result;
}

} // namespace toxal::fem
