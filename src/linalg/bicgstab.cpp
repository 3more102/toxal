#include "toxal/linalg/bicgstab.hpp"
#include "toxal/linalg/incomplete_lu.hpp"
#include "csr_workspace_access.hpp"
#include "krylov_dot.hpp"
#include "krylov_norm.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace toxal::linalg {
namespace {

[[nodiscard]] bool all_finite(const std::span<const double> values) {
    return std::all_of(values.begin(), values.end(), [](const double value) {
        return std::isfinite(value);
    });
}

// Test orthogonality independently of the units of either vector.
[[nodiscard]] bool near_orthogonal(
    const detail::ScaledDot& product, double left_norm, double right_norm
) {
    if (!(left_norm > 0.0) || !(right_norm > 0.0) ||
        !std::isfinite(left_norm) || !std::isfinite(right_norm)) {
        return true;
    }
    const double cosine = detail::dot_ratio(product, detail::norm_product(left_norm, right_norm));
    return !std::isfinite(cosine) ||
           std::abs(cosine) <= 16.0 * std::numeric_limits<double>::epsilon();
}

} // namespace

SolverResult solve_bicgstab(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const SolverOptions& options,
    const std::span<const double> initial_guess
) {
    if (matrix.rows() == 0 || matrix.rows() != matrix.columns()) {
        throw std::invalid_argument("BiCGSTAB requires a non-empty square matrix.");
    }
    if (right_hand_side.size() != matrix.rows()) {
        throw std::invalid_argument("BiCGSTAB right-hand-side dimension mismatch.");
    }
    if (!initial_guess.empty() && initial_guess.size() != matrix.columns()) {
        throw std::invalid_argument("BiCGSTAB initial-guess dimension mismatch.");
    }
    if (options.max_iterations == 0) {
        throw std::invalid_argument("BiCGSTAB iteration limit must be positive.");
    }
    if (!std::isfinite(options.relative_tolerance) ||
        !std::isfinite(options.absolute_tolerance) ||
        options.relative_tolerance < 0.0 ||
        options.absolute_tolerance < 0.0 ||
        (options.relative_tolerance == 0.0 && options.absolute_tolerance == 0.0)) {
        throw std::invalid_argument(
            "BiCGSTAB tolerances must be finite, non-negative, and not both zero."
        );
    }
    if (!all_finite(right_hand_side) || !all_finite(initial_guess)) {
        throw std::invalid_argument("BiCGSTAB input vectors must contain only finite values.");
    }
    if (options.preconditioner != PreconditionerType::None &&
        options.preconditioner != PreconditionerType::Jacobi &&
        options.preconditioner != PreconditionerType::IncompleteLu0 &&
        options.preconditioner != PreconditionerType::SafeguardedIncompleteLu0) {
        throw std::invalid_argument("Unsupported BiCGSTAB preconditioner.");
    }

    std::optional<IncompleteLu0> ilu;
    if (options.preconditioner == PreconditionerType::IncompleteLu0 ||
        options.preconditioner == PreconditionerType::SafeguardedIncompleteLu0) {
        ilu.emplace(matrix, options.preconditioner == PreconditionerType::SafeguardedIncompleteLu0);
    }
    std::vector<double> inverse_diagonal;
    if (options.preconditioner == PreconditionerType::Jacobi) {
        inverse_diagonal = matrix.diagonal();
        for (double& diagonal : inverse_diagonal) {
            if (!std::isfinite(diagonal) || diagonal == 0.0) {
                throw std::invalid_argument(
                    "BiCGSTAB Jacobi preconditioning requires a finite, nonzero diagonal."
                );
            }

            diagonal = 1.0 / diagonal;
            if (!std::isfinite(diagonal)) {
                throw std::invalid_argument(
                    "BiCGSTAB Jacobi inverse diagonal is outside the supported numeric range."
                );
            }
        }
    }

    const auto apply_preconditioner = [&](
        std::span<const double> input, std::span<double> work
    ) -> std::span<const double> {
        if(ilu){ilu->solve_into(input,work);return work;}
        if (inverse_diagonal.empty()) return input;
        for (std::size_t index = 0; index < input.size(); ++index) {
            work[index] = inverse_diagonal[index] * input[index];
        }
        return work;
    };

    const auto compute_true_residual = [&](
        std::span<const double> solution, std::span<double> residual
    ) {
        detail::CsrWorkspaceAccess::multiply(matrix, solution, residual);
        for (std::size_t index = 0; index < residual.size(); ++index) {
            residual[index] = right_hand_side[index] - residual[index];
        }
    };

    std::vector<double> solution(matrix.columns(), 0.0);
    if (!initial_guess.empty()) {
        std::copy(initial_guess.begin(), initial_guess.end(), solution.begin());
    }

    std::vector<double> residual(matrix.rows());
    compute_true_residual(solution, residual);
    if (!all_finite(residual)) {
        throw std::overflow_error("Initial BiCGSTAB residual is non-finite.");
    }

    SolverResult result;
    if (ilu) {
        const auto& d=ilu->diagnostics();
        result.ilu0_modified_pivots=d.modified_pivots;
        result.ilu0_stored_nonzeros=d.stored_nonzeros;
        result.ilu0_minimum_relative_pivot=d.minimum_relative_pivot;
        result.ilu0_maximum_multiplier=d.maximum_multiplier;
    }
    result.initial_residual_norm = detail::euclidean_norm(residual);
    result.residual_norm = result.initial_residual_norm;

    if (!std::isfinite(result.initial_residual_norm)) {
        throw std::overflow_error("Initial BiCGSTAB residual norm overflowed.");
    }

    const double convergence_threshold = std::max(
        options.absolute_tolerance,
        options.relative_tolerance * result.initial_residual_norm
    );
    if (!std::isfinite(convergence_threshold)) {
        throw std::invalid_argument("BiCGSTAB convergence threshold overflowed.");
    }

    if (result.residual_norm <= convergence_threshold) {
        result.solution = std::move(solution);
        result.converged = true;
        result.message = "Initial guess satisfies the convergence criterion.";
        return result;
    }

    // Recurrence coefficients can fail after earlier corrections were
    // rounded into the physical iterate. Report the norm of the field we
    // actually return, never a prior recursive estimate. Reuse the residual
    // buffer: no caller will resume the recurrence after a breakdown.
    const auto breakdown = [&](std::size_t iterations, const char* message, bool audit = true) {
        if (audit && all_finite(solution)) {
            compute_true_residual(solution, residual);
            result.residual_norm = all_finite(residual)
                ? detail::euclidean_norm(residual)
                : std::numeric_limits<double>::infinity();
        } else {
            // Either the iterate is non-finite, or the caller already found
            // that its explicit norm cannot be represented.
            result.residual_norm = std::numeric_limits<double>::infinity();
        }
        result.solution = std::move(solution);
        result.iterations = iterations;
        result.message = message;
        return std::move(result);
    };

    std::vector<double> shadow_residual(residual.size());
    std::vector<double> direction(residual.size());
    // The previous A*p is dead once the direction is updated.
    std::vector<double> product(residual.size());
    std::vector<double> intermediate_residual(residual.size());
    std::vector<double> second_product(residual.size());
    std::vector<double> direction_work(ilu?matrix.rows():inverse_diagonal.size());
    std::vector<double> intermediate_work(ilu?matrix.rows():inverse_diagonal.size());

    detail::ScaledDot previous_rho{};
    double alpha = 1.0;
    double omega = 1.0;
    double residual_unit = 1.0;
    double shadow_norm = 0.0;
    double residual_norm = 0.0;
    bool restart = true;

    for (std::size_t iteration = 0; iteration < options.max_iterations; ++iteration) {
        if (restart) {
            // Solve for corrections in units of the physical residual. A common
            // rescaling of A and b would otherwise square that scale in A*p.
            residual_unit = std::scalbn(1.0, std::ilogb(result.residual_norm));
            for (double& value : residual) value /= residual_unit;
            shadow_residual = residual;
            residual_norm = shadow_norm = detail::euclidean_norm(residual);
        }
        const auto rho = detail::dot(shadow_residual, residual);

        if (near_orthogonal(rho, shadow_norm, residual_norm)) {
            return breakdown(iteration,
                "BiCGSTAB breakdown: rho became zero or numerically singular.");
        }

        if (restart) {
            direction = residual;
            restart = false;
        } else {
            const double beta = detail::dot_ratio(rho, previous_rho) * (alpha / omega);
            if (!std::isfinite(beta)) {
                return breakdown(iteration,
                    "BiCGSTAB breakdown: beta became non-finite.");
            }

            for (std::size_t index = 0; index < direction.size(); ++index) {
                direction[index] = residual[index] +
                    beta * (direction[index] - omega * product[index]);
            }
        }

        const auto preconditioned_direction = apply_preconditioner(direction, direction_work);
        detail::CsrWorkspaceAccess::multiply(matrix, preconditioned_direction, product);

        const auto denominator = detail::dot(shadow_residual, product);

        if (near_orthogonal(denominator, shadow_norm, detail::euclidean_norm(product))) {
            return breakdown(iteration,
                "BiCGSTAB breakdown: alpha denominator became zero or numerically singular.");
        }

        alpha = detail::dot_ratio(rho, denominator);
        if (!std::isfinite(alpha)) {
            return breakdown(iteration,
                "BiCGSTAB breakdown: alpha became non-finite.");
        }

        for (std::size_t index = 0; index < residual.size(); ++index) {
            intermediate_residual[index] = residual[index] - alpha * product[index];
        }

        if (!all_finite(intermediate_residual)) {
            return breakdown(iteration + 1,
                "BiCGSTAB breakdown: intermediate residual became non-finite.");
        }

        const double intermediate_norm = detail::euclidean_norm(intermediate_residual);
        if (!std::isfinite(intermediate_norm)) {
            return breakdown(iteration + 1,
                "BiCGSTAB breakdown: intermediate residual norm became non-finite.");
        }

        if (residual_unit * intermediate_norm <= convergence_threshold) {
            for (std::size_t index = 0; index < solution.size(); ++index) {
                solution[index] += residual_unit * (alpha * preconditioned_direction[index]);
            }
            if (!all_finite(solution)) {
                return breakdown(iteration + 1,
                    "BiCGSTAB breakdown: solution became non-finite.", false);
            }

            compute_true_residual(solution, residual);
            if (!all_finite(residual)) {
                return breakdown(iteration + 1,
                    "BiCGSTAB breakdown: recomputed true residual became non-finite.", false);
            }

            result.residual_norm = detail::euclidean_norm(residual);
            result.iterations = iteration + 1;

            if (std::isfinite(result.residual_norm) &&
                result.residual_norm <= convergence_threshold) {
                result.solution = std::move(solution);
                result.converged = true;
                result.message = ilu ? "Converged with ILU(0)-preconditioned BiCGSTAB." : options.preconditioner == PreconditionerType::Jacobi
                    ? "Converged with Jacobi-preconditioned BiCGSTAB."
                    : "BiCGSTAB converged.";
                return result;
            }

            if (!std::isfinite(result.residual_norm)) {
                return breakdown(result.iterations,
                    "BiCGSTAB breakdown: true residual norm became non-finite.", false);
            }

            restart = true;
            continue;
        }

        const auto preconditioned_intermediate =
            apply_preconditioner(intermediate_residual, intermediate_work);
        detail::CsrWorkspaceAccess::multiply(matrix, preconditioned_intermediate, second_product);

        const double second_norm = detail::euclidean_norm(second_product);
        const auto stabilization_product = detail::dot(second_product, intermediate_residual);
        if (near_orthogonal(stabilization_product, second_norm, intermediate_norm)) {
            return breakdown(iteration + 1,
                "BiCGSTAB breakdown: stabilization product is zero or numerically orthogonal.");
        }

        omega = detail::dot_ratio(stabilization_product, detail::norm_product(second_norm, second_norm));
        if (!std::isfinite(omega) || omega == 0.0) {
            return breakdown(iteration + 1,
                "BiCGSTAB breakdown: omega became zero or non-finite.");
        }

        for (std::size_t index = 0; index < solution.size(); ++index) {
            solution[index] += residual_unit * (
                alpha * preconditioned_direction[index] +
                omega * preconditioned_intermediate[index]
            );

            residual[index] =
                intermediate_residual[index] - omega * second_product[index];
        }

        if (!all_finite(solution) || !all_finite(residual)) {
            return breakdown(iteration + 1,
                "BiCGSTAB breakdown: solution or residual became non-finite.");
        }

        result.iterations = iteration + 1;
        residual_norm = detail::euclidean_norm(residual);
        result.residual_norm = residual_unit * residual_norm;

        if (!std::isfinite(result.residual_norm)) {
            return breakdown(result.iterations,
                "BiCGSTAB breakdown: residual norm became non-finite.");
        }

        // A rounded correction can leave the true residual on either side
        // of the recursive estimate. Certify the final iterate even when the
        // estimate would not trigger the ordinary convergence check.
        const bool at_iteration_limit = result.iterations == options.max_iterations;
        if (result.residual_norm <= convergence_threshold || at_iteration_limit) {
            compute_true_residual(solution, residual);
            if (!all_finite(residual)) {
                return breakdown(result.iterations,
                    "BiCGSTAB breakdown: recomputed true residual became non-finite.", false);
            }

            result.residual_norm = detail::euclidean_norm(residual);
            if (!std::isfinite(result.residual_norm)) {
                return breakdown(result.iterations,
                    "BiCGSTAB breakdown: true residual norm became non-finite.", false);
            }

            if (result.residual_norm <= convergence_threshold) {
                result.solution = std::move(solution);
                result.converged = true;
                result.message = ilu ? "Converged with ILU(0)-preconditioned BiCGSTAB." : options.preconditioner == PreconditionerType::Jacobi
                    ? "Converged with Jacobi-preconditioned BiCGSTAB."
                    : "BiCGSTAB converged.";
                return result;
            }

            if (at_iteration_limit) break;
            restart = true;
            continue;
        }

        previous_rho = rho;
    }

    result.solution = std::move(solution);
    result.message = "BiCGSTAB reached the maximum iteration count before convergence.";
    return result;
}

} // namespace toxal::linalg
