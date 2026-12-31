#include "toxal/linalg/conjugate_gradient.hpp"
#include "toxal/linalg/incomplete_cholesky.hpp"
#include "csr_workspace_access.hpp"
#include "cg_preconditioner.hpp"
#include "krylov_dot.hpp"
#include "krylov_norm.hpp"
#include "shared_matrix_cg_cache.hpp"
#include <array>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace toxal::linalg {

namespace detail {

// This solver supplies a correctly sized work vector for IC(0).
class CgWorkspaceAccess {
public:
    static void apply(const IncompleteCholesky0& factor, std::span<const double> rhs,
                      std::span<double> output) {
        factor.validate_rhs(rhs);
        std::copy(rhs.begin(), rhs.end(), output.begin());
        factor.solve_in_place(output);
    }
};

} // namespace detail

namespace {

using detail::ScaledDot;
using detail::dot;
using detail::dot_ratio;
using detail::euclidean_norm;

[[nodiscard]] bool all_finite(const std::span<const double> values) {
    return std::all_of(values.begin(), values.end(), [](const double value) {
        return std::isfinite(value);
    });
}

// Apply a quotient of scaled inner products to a vector entry without
// materializing alpha (or alpha times the residual unit) outside binary64.
[[nodiscard]] double ratio_times_value(
    const ScaledDot& numerator, const ScaledDot& denominator,
    double value, int additional_exponent = 0
) {
    if (value == 0.0 || !std::isfinite(value)) return value;
    int value_exponent = 0;
    const double mantissa = std::frexp(value, &value_exponent);
    return std::scalbn((numerator.mantissa / denominator.mantissa) * mantissa,
        numerator.exponent - denominator.exponent + value_exponent + additional_exponent);
}

} // namespace

namespace {

// Null timers do not call the clock. The active scopes do not overlap,
// allowing the caller to attribute the remaining time to vector work,
// validation, solver bookkeeping and timing overhead.
class CgStage {
public:
    explicit CgStage(double* target, std::size_t* calls = nullptr,
                     CgMatvecStageTimings* component = nullptr)
        : target_(target), component_(component), begin_(target ? Clock::now() : Clock::time_point{}) {
        if (calls) ++*calls;
        if (component_) ++component_->calls;
    }
    ~CgStage() {
        if (!target_) return;
        const auto elapsed=std::chrono::duration<double>(Clock::now()-begin_).count();
        *target_ += elapsed;
        if (component_) component_->seconds += elapsed;
    }
    CgStage(const CgStage&) = delete;
    CgStage& operator=(const CgStage&) = delete;
private:
    using Clock = std::chrono::steady_clock;
    double* target_;
    CgMatvecStageTimings* component_;
    Clock::time_point begin_;
};

SolverResult solve_conjugate_gradient_impl(
    const CsrMatrix* matrix,
    const std::span<const double> right_hand_side,
    const SolverOptions& options,
    const std::span<const double> initial_guess,
    const IncompleteCholesky0* reused_factor,
    const detail::CompactIc0Factor* compact_factor = nullptr,
    ConjugateGradientTimings* timings = nullptr,
    const detail::CgInverseAction* inverse_action = nullptr,
    const detail::CgOperatorAction* operator_action = nullptr
) {
    const auto n = matrix ? matrix->rows() : operator_action->dimension;
    if (n == 0 || (matrix && matrix->rows() != matrix->columns())) {
        throw std::invalid_argument("Conjugate gradient requires a non-empty square matrix.");
    }
    if (right_hand_side.size() != n) {
        throw std::invalid_argument("Conjugate-gradient right-hand-side dimension mismatch.");
    }
    if (!initial_guess.empty() && initial_guess.size() != n) {
        throw std::invalid_argument("Conjugate-gradient initial-guess dimension mismatch.");
    }
    if (options.max_iterations == 0) {
        throw std::invalid_argument("Conjugate-gradient iteration limit must be positive.");
    }
    if (!std::isfinite(options.relative_tolerance) ||
        !std::isfinite(options.absolute_tolerance) ||
        options.relative_tolerance < 0.0 ||
        options.absolute_tolerance < 0.0 ||
        (options.relative_tolerance == 0.0 && options.absolute_tolerance == 0.0)) {
        throw std::invalid_argument(
            "Conjugate-gradient tolerances must be finite, non-negative, and not both zero."
        );
    }
    if (!all_finite(right_hand_side) || !all_finite(initial_guess)) {
        throw std::invalid_argument("Conjugate-gradient input vectors must contain only finite values.");
    }
    if (options.preconditioner != PreconditionerType::None &&
        options.preconditioner != PreconditionerType::Jacobi &&
        options.preconditioner != PreconditionerType::IncompleteCholesky0 &&
        options.preconditioner != PreconditionerType::ShiftedIncompleteCholesky0) {
        throw std::invalid_argument("Unsupported conjugate-gradient preconditioner.");
    }

    std::optional<IncompleteCholesky0> incomplete_factor;
    double used_shift = 0.0;
    std::size_t shift_attempts = 0;
    std::vector<double> jacobi_diagonal;
    {
        CgStage setup(timings ? &timings->setup_seconds : nullptr);
        if (options.preconditioner == PreconditionerType::Jacobi) {
            if (matrix) jacobi_diagonal = matrix->diagonal();
            else jacobi_diagonal.assign(operator_action->diagonal.begin(), operator_action->diagonal.end());
            for (const double diagonal : jacobi_diagonal) {
                if (!std::isfinite(diagonal) || diagonal <= 0.0) {
                    throw std::invalid_argument(
                        "Jacobi preconditioning requires a finite, strictly positive diagonal."
                    );
                }
            }
        } else if (options.preconditioner == PreconditionerType::ShiftedIncompleteCholesky0) {
            // Use strict IC(0) when possible; otherwise apply a bounded
            // sequence of dimensionless positive diagonal shifts to M,
            // never to A. Other validation errors propagate immediately.
            constexpr std::array shifts{0.0, 1.0e-4, 1.0e-3, 1.0e-2, 1.0e-1, 1.0, 10.0, 100.0};
            for (double shift : shifts) {
                ++shift_attempts;
                if (timings) ++timings->factor_builds;
                try {
                    incomplete_factor.emplace(*matrix, shift);
                    used_shift = shift;
                    break;
                } catch (const detail::Ic0PivotFailure&) {
                    if (shift == shifts.back()) throw;
                }
            }
        } else if (options.preconditioner == PreconditionerType::IncompleteCholesky0 &&
                   reused_factor == nullptr && compact_factor == nullptr) {
            incomplete_factor.emplace(*matrix);
            if (timings) ++timings->factor_builds;
        } else if ((reused_factor != nullptr || compact_factor != nullptr) &&
                   (options.preconditioner != PreconditionerType::IncompleteCholesky0 ||
                    (reused_factor ? reused_factor->dimension() : compact_factor->dimension()) != n)) {
            throw std::invalid_argument("Cached IC(0) factor does not match the CG system.");
        }
    }

    std::vector<double> solution(n, 0.0);
    if (!initial_guess.empty()) {
        std::copy(initial_guess.begin(), initial_guess.end(), solution.begin());
    }

    const auto matvec_stage = [&](auto member) {
        return CgStage(timings ? &timings->matvec_seconds : nullptr,
                       timings ? &timings->matvec_calls : nullptr,
                       timings ? &(timings->*member) : nullptr);
    };
    const auto multiply_into = [&](const auto& input, auto& output, auto member) {
        const auto stage=matvec_stage(member);
        if (matrix) detail::CsrWorkspaceAccess::multiply(*matrix, input, output);
        else operator_action->apply(operator_action->context, input, output);
    };
    std::vector<double> residual;
    {
        const auto stage=matvec_stage(&ConjugateGradientTimings::initial_matvec);
        if (matrix) residual = matrix->multiply(solution);
        else { residual.resize(n); operator_action->apply(operator_action->context, solution, residual); }
    }
    const auto subtract_product_from_rhs = [&] {
        for (std::size_t index = 0; index < residual.size(); ++index) {
            residual[index] = right_hand_side[index] - residual[index];
        }
    };
    subtract_product_from_rhs();
    if (!all_finite(residual)) {
        throw std::overflow_error("Initial conjugate-gradient residual is non-finite.");
    }

    SolverResult result;
    result.ic0_relative_shift = used_shift;
    result.ic0_factor_attempts = shift_attempts;
    result.initial_residual_norm = euclidean_norm(residual);
    result.residual_norm = result.initial_residual_norm;

    if (!std::isfinite(result.initial_residual_norm)) {
        throw std::overflow_error("Initial conjugate-gradient residual norm overflowed.");
    }

    const double convergence_threshold = std::max(
        options.absolute_tolerance,
        options.relative_tolerance * result.initial_residual_norm
    );
    if (!std::isfinite(convergence_threshold)) {
        throw std::invalid_argument("Conjugate-gradient convergence threshold overflowed.");
    }

    if (result.residual_norm <= convergence_threshold) {
        result.solution = std::move(solution);
        result.converged = true;
        result.message = "Initial guess satisfies the convergence criterion.";
        return result;
    }

    // In exceptional unpreconditioned systems, the physical residual can
    // carry the same extreme common scale as A. A*p would then square
    // that scale even though the solution is ordinary. Use a power-of-two
    // residual unit for the recurrence while retaining physical solution,
    // true residual, threshold and reported norms. Ordinary and explicitly
    // preconditioned paths retain their established arithmetic.
    const int initial_exponent = std::ilogb(result.initial_residual_norm);
    const bool normalized_residual =
        options.preconditioner == PreconditionerType::None &&
        inverse_action == nullptr && (initial_exponent < -400 || initial_exponent > 400);
    const int residual_exponent = normalized_residual ? initial_exponent : 0;
    const auto scale_physical_residual = [&] {
        if (normalized_residual) {
            for (double& value : residual) value = std::scalbn(value, -residual_exponent);
        }
    };
    scale_physical_residual();

    // q = A*p dies after the residual update. Reuse the same memory for
    // z = M^-1*r, including after a true-residual replacement. The identity
    // preconditioner can simply read r directly.
    std::vector<double> workspace(residual.size());
    const auto apply_preconditioner = [&]() -> const std::vector<double>& {
        if (!inverse_action && options.preconditioner == PreconditionerType::None) {
            return residual;
        }
        CgStage stage(timings ? &timings->preconditioner_seconds : nullptr,
                      timings ? &timings->preconditioner_calls : nullptr);
        if (inverse_action) {
            inverse_action->apply(inverse_action->context, residual, workspace);
        } else if (reused_factor != nullptr) {
            detail::CgWorkspaceAccess::apply(*reused_factor, residual, workspace);
        } else if (compact_factor != nullptr) {
            compact_factor->apply_into(residual, workspace);
        } else if (incomplete_factor) {
            detail::CgWorkspaceAccess::apply(*incomplete_factor, residual, workspace);
        } else {
            for (std::size_t index = 0; index < residual.size(); ++index) {
                // 1/d can overflow even when r/d is representable.
                workspace[index] = residual[index] / jacobi_diagonal[index];
            }
        }
        return workspace;
    };
    const auto& initial_preconditioned = apply_preconditioner();
    ScaledDot rho = dot(residual, initial_preconditioned);

    if (!std::isfinite(rho.mantissa) || rho.mantissa <= 0.0) {
        result.solution = std::move(solution);
        result.message = "CG breakdown: preconditioned residual product is non-positive or non-finite.";
        return result;
    }

    // A recurrence can break after a rounded step was stored in solution.
    // Audit the returned iterate without allocating another large vector.
    const auto breakdown = [&](std::size_t iterations, const char* message) {
        if (all_finite(solution)) {
            multiply_into(solution, residual, &ConjugateGradientTimings::true_residual_matvec);
            subtract_product_from_rhs();
            result.residual_norm = all_finite(residual)
                ? euclidean_norm(residual)
                : std::numeric_limits<double>::infinity();
        } else {
            result.residual_norm = std::numeric_limits<double>::infinity();
        }
        result.solution = std::move(solution);
        result.iterations = iterations;
        result.message = message;
        return std::move(result);
    };

    std::vector<double> direction(initial_preconditioned.begin(), initial_preconditioned.end());

    for (std::size_t iteration = 0; iteration < options.max_iterations; ++iteration) {
        multiply_into(direction, workspace, &ConjugateGradientTimings::direction_matvec);
        const ScaledDot curvature = dot(direction, workspace);

        if (!std::isfinite(curvature.mantissa) || curvature.mantissa <= 0.0) {
            return breakdown(iteration,
                "CG breakdown: non-positive or non-finite search-direction curvature.");
        }

        if (normalized_residual) {
            for (std::size_t index = 0; index < solution.size(); ++index) {
                solution[index] += ratio_times_value(
                    rho, curvature, direction[index], residual_exponent);
                residual[index] -= ratio_times_value(rho, curvature, workspace[index]);
            }
        } else {
            const double alpha = dot_ratio(rho, curvature);
            if (!std::isfinite(alpha)) {
                return breakdown(iteration, "CG breakdown: non-finite step length.");
            }

            for (std::size_t index = 0; index < solution.size(); ++index) {
                solution[index] += alpha * direction[index];
                residual[index] -= alpha * workspace[index];
            }
        }

        if (!all_finite(solution) || !all_finite(residual)) {
            return breakdown(iteration + 1,
                "CG breakdown: solution or residual became non-finite.");
        }

        result.iterations = iteration + 1;
        result.residual_norm = euclidean_norm(residual);
        if (normalized_residual) {
            result.residual_norm = std::scalbn(result.residual_norm, residual_exponent);
        }

        if (!std::isfinite(result.residual_norm)) {
            return breakdown(result.iterations, "CG breakdown: residual norm became non-finite.");
        }

        const bool recursive_below_tolerance = result.residual_norm <= convergence_threshold;
        const bool at_iteration_limit = result.iterations == options.max_iterations;
        if (recursive_below_tolerance || at_iteration_limit) {
            // Certify convergence and report an actual b-A*x at an iteration
            // limit, not just the potentially drifted recursive estimate.
            multiply_into(solution, residual, &ConjugateGradientTimings::true_residual_matvec);
            subtract_product_from_rhs();

            if (!all_finite(residual)) {
                result.residual_norm = std::numeric_limits<double>::infinity();
                result.solution = std::move(solution);
                result.message = "CG breakdown: recomputed true residual became non-finite.";
                return result;
            }

            result.residual_norm = euclidean_norm(residual);
            if (!std::isfinite(result.residual_norm)) {
                result.solution = std::move(solution);
                result.message = "CG breakdown: true residual norm became non-finite.";
                return result;
            }

            if (recursive_below_tolerance && result.residual_norm <= convergence_threshold) {
                result.solution = std::move(solution);
                result.converged = true;
                if (inverse_action) {
                    result.message = "Converged with external SPD preconditioning.";
                } else if (options.preconditioner == PreconditionerType::ShiftedIncompleteCholesky0) {
                    result.message = "Converged with safeguarded IC(0) preconditioning.";
                } else if (options.preconditioner == PreconditionerType::IncompleteCholesky0) {
                    result.message = "Converged with IC(0) preconditioning.";
                } else if (options.preconditioner == PreconditionerType::Jacobi) {
                    result.message = "Converged with Jacobi preconditioning.";
                } else {
                    result.message = "Converged.";
                }
                return result;
            }

            // No next iteration means there is no direction to prepare.
            // Retain the existing two-gate acceptance rule at the limit.
            if (at_iteration_limit) break;

            // The recursive residual drifted below tolerance before the true
            // residual did. Restart from the recomputed residual, expressed
            // in the same recurrence units when exceptional scaling is active.
            scale_physical_residual();
            const auto& preconditioned_residual = apply_preconditioner();
            rho = dot(residual, preconditioned_residual);

            if (!std::isfinite(rho.mantissa) || rho.mantissa <= 0.0) {
                result.solution = std::move(solution);
                result.message = "CG breakdown after true-residual restart.";
                return result;
            }

            std::copy(preconditioned_residual.begin(), preconditioned_residual.end(), direction.begin());
            continue;
        }

        const auto& preconditioned_residual = apply_preconditioner();
        const ScaledDot next_rho = dot(residual, preconditioned_residual);

        if (!std::isfinite(next_rho.mantissa) || next_rho.mantissa <= 0.0) {
            return breakdown(result.iterations,
                "CG breakdown: preconditioned residual product is non-positive or non-finite.");
        }

        const double beta = dot_ratio(next_rho, rho);
        if (!std::isfinite(beta)) {
            return breakdown(result.iterations, "CG breakdown: non-finite direction update.");
        }

        for (std::size_t index = 0; index < direction.size(); ++index) {
            direction[index] = preconditioned_residual[index] + beta * direction[index];
        }
        rho = next_rho;
    }

    result.solution = std::move(solution);
    result.message = "Maximum iteration count reached before convergence.";
    return result;
}

} // namespace

SolverResult solve_conjugate_gradient(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const SolverOptions& options,
    const std::span<const double> initial_guess
) {
    return solve_conjugate_gradient_impl(
        &matrix, right_hand_side, options, initial_guess, nullptr);
}

SolverResult detail::solve_cg_with_inverse_action(
    const CsrMatrix& matrix, std::span<const double> rhs,
    const SolverOptions& options, CgInverseAction action,
    std::span<const double> initial_guess, ConjugateGradientTimings* timings
) {
    if (timings) *timings = {};
    if (!action.apply || options.preconditioner != PreconditionerType::None)
        throw std::invalid_argument("A custom CG inverse action replaces the standard preconditioner.");
    return solve_conjugate_gradient_impl(&matrix, rhs, options, initial_guess,
                                         nullptr, nullptr, timings, &action);
}

SolverResult detail::solve_cg_with_operator_action(
    CgOperatorAction action, std::span<const double> rhs,
    const SolverOptions& options, std::span<const double> initial_guess,
    ConjugateGradientTimings* timings
) {
    if (timings) *timings = {};
    if (!action.apply ||
        (options.preconditioner != PreconditionerType::None &&
         options.preconditioner != PreconditionerType::Jacobi) ||
        (options.preconditioner == PreconditionerType::Jacobi &&
         action.diagonal.size() != action.dimension)) {
        throw std::invalid_argument("Matrix-free CG supports only None or Jacobi with a matching diagonal.");
    }
    return solve_conjugate_gradient_impl(nullptr, rhs, options, initial_guess,
                                         nullptr, nullptr, timings, nullptr, &action);
}

SolverResult detail::solve_cg_profiled(
    const CsrMatrix& matrix, std::span<const double> rhs,
    const SolverOptions& options, std::span<const double> initial_guess,
    ConjugateGradientTimings& timings
) {
    timings = {};
    return solve_conjugate_gradient_impl(&matrix, rhs, options, initial_guess,
                                         nullptr, nullptr, &timings);
}

SolverResult CachedConjugateGradient::solve(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const SolverOptions& options,
    const std::span<const double> initial_guess
) {
    if (options.preconditioner != PreconditionerType::IncompleteCholesky0) {
        return solve_conjugate_gradient(matrix, right_hand_side, options, initial_guess);
    }

    // Canonical CSR storage makes exact matrix identity a linear array comparison.
    const bool identical = cached_matrix_.has_value() && cached_factor_.has_value() &&
        cached_matrix_->exactly_equal(matrix);

    if (!identical) {
        // Build everything before replacing the previous valid cache.
        IncompleteCholesky0 next_factor(matrix);
        CsrMatrix next_matrix = matrix;
        cached_matrix_ = std::move(next_matrix);
        cached_factor_ = std::move(next_factor);
        ++factor_builds_;
    }

    return solve_conjugate_gradient_impl(
        &matrix, right_hand_side, options, initial_guess, &*cached_factor_);
}

SolverResult detail::SharedMatrixCgCache::solve(
    const std::shared_ptr<const CsrMatrix>& matrix,
    const std::span<const double> rhs,
    const SolverOptions& options,
    const std::span<const double> initial_guess,
    ConjugateGradientTimings* timings
) {
    if (timings) *timings = {};
    if (!matrix) {
        throw std::invalid_argument("Shared CG requires an owned CSR matrix.");
    }
    if (options.preconditioner != PreconditionerType::IncompleteCholesky0) {
        return solve_conjugate_gradient_impl(matrix.get(), rhs, options, initial_guess, nullptr, nullptr, timings);
    }

    {
        CgStage setup(timings ? &timings->setup_seconds : nullptr);
        const bool identical = factor_ && key_ &&
            (key_ == matrix || key_->exactly_equal(*matrix));
        if (!identical) {
            // A failed factorization leaves the previous valid pair untouched.
            CompactIc0Factor next_factor(*matrix);
            factor_ = std::move(next_factor);
            ++factor_builds_;
            if (timings) ++timings->factor_builds;
        }
        // Adopting the current owner (also on an exact-value hit) avoids keeping
        // a distinct CSR allocation alive when its immutable values are equal.
        key_ = matrix;
    }

    return solve_conjugate_gradient_impl(matrix.get(), rhs, options, initial_guess, nullptr, &*factor_, timings);
}

} // namespace toxal::linalg
