#include "toxal/linalg/gmres.hpp"
#include "toxal/linalg/incomplete_lu.hpp"
#include "krylov_norm.hpp"
#include "csr_workspace_access.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::linalg {
namespace {

[[nodiscard]] double dot(
    const std::vector<double>& left,
    const std::vector<double>& right
) {
    double result = 0.0;
    for (std::size_t index = 0; index < left.size(); ++index) {
        result += left[index] * right[index];
    }
    return result;
}

[[nodiscard]] bool all_finite(const std::span<const double> values) {
    return std::all_of(values.begin(), values.end(), [](const double value) {
        return std::isfinite(value);
    });
}

[[nodiscard]] bool near_zero(const double value, const double scale) {
    if (!std::isfinite(value) || !std::isfinite(scale) || scale < 0.0) {
        return true;
    }
    return std::abs(value) <=
        32.0 * std::numeric_limits<double>::epsilon() * scale;
}

} // namespace

static SolverResult gmres_impl(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const GmresOptions& options,
    const std::span<const double> initial_guess,
    bool refine_ilu
) {
    const SolverOptions& solver_options = options.solver;

    if (matrix.rows() == 0 || matrix.rows() != matrix.columns()) {
        throw std::invalid_argument("GMRES requires a non-empty square matrix.");
    }
    if (right_hand_side.size() != matrix.rows()) {
        throw std::invalid_argument("GMRES right-hand-side dimension mismatch.");
    }
    if (!initial_guess.empty() && initial_guess.size() != matrix.columns()) {
        throw std::invalid_argument("GMRES initial-guess dimension mismatch.");
    }
    if (solver_options.max_iterations == 0) {
        throw std::invalid_argument("GMRES iteration limit must be positive.");
    }
    if (options.restart == 0) {
        throw std::invalid_argument("GMRES restart length must be positive.");
    }
    if (!std::isfinite(solver_options.relative_tolerance) ||
        !std::isfinite(solver_options.absolute_tolerance) ||
        solver_options.relative_tolerance < 0.0 ||
        solver_options.absolute_tolerance < 0.0 ||
        (solver_options.relative_tolerance == 0.0 &&
         solver_options.absolute_tolerance == 0.0)) {
        throw std::invalid_argument(
            "GMRES tolerances must be finite, non-negative, and not both zero."
        );
    }
    if (!all_finite(right_hand_side) || !all_finite(initial_guess)) {
        throw std::invalid_argument("GMRES input vectors must contain only finite values.");
    }
    if (solver_options.preconditioner != PreconditionerType::None &&
        solver_options.preconditioner != PreconditionerType::Jacobi &&
        solver_options.preconditioner != PreconditionerType::IncompleteLu0 &&
        solver_options.preconditioner != PreconditionerType::SafeguardedIncompleteLu0) {
        throw std::invalid_argument("Unsupported GMRES preconditioner.");
    }

    std::optional<IncompleteLu0> ilu;
    if (solver_options.preconditioner == PreconditionerType::IncompleteLu0 ||
        solver_options.preconditioner == PreconditionerType::SafeguardedIncompleteLu0) {
        ilu.emplace(matrix, solver_options.preconditioner == PreconditionerType::SafeguardedIncompleteLu0);
    }
    std::vector<double> inverse_diagonal;
    if (solver_options.preconditioner == PreconditionerType::Jacobi) {
        const std::vector<double> diagonal = matrix.diagonal();
        inverse_diagonal.resize(diagonal.size(), 0.0);

        for (std::size_t index = 0; index < diagonal.size(); ++index) {
            if (!std::isfinite(diagonal[index]) || diagonal[index] == 0.0) {
                throw std::invalid_argument(
                    "GMRES Jacobi preconditioning requires a finite, nonzero diagonal."
                );
            }

            inverse_diagonal[index] = 1.0 / diagonal[index];
            if (!std::isfinite(inverse_diagonal[index])) {
                throw std::invalid_argument(
                    "GMRES Jacobi inverse diagonal is outside the supported numeric range."
                );
            }
        }
    }

    if (refine_ilu && !ilu)
        throw std::invalid_argument("Refined GMRES requires an ILU(0) mode.");
    std::vector<double> correction(refine_ilu ? matrix.rows() : 0);
    std::vector<double> preconditioned(ilu?matrix.rows():inverse_diagonal.size());
    const auto apply_preconditioner = [&](std::span<const double> input)
        -> std::span<const double> {
        if (ilu) {
            ilu->solve_into(input, preconditioned);
            if (refine_ilu) {
                // Fixed two-sweep map B(2I - AB), B = ILU(0) solve.
                detail::CsrWorkspaceAccess::multiply(matrix, preconditioned, correction);
                for (std::size_t i = 0; i < input.size(); ++i)
                    correction[i] = input[i] - correction[i];
                if (!all_finite(correction))
                    throw std::overflow_error("Non-finite ILU correction residual.");
                ilu->solve_into(correction, correction);
                for (std::size_t i = 0; i < input.size(); ++i)
                    preconditioned[i] += correction[i];
                if (!all_finite(preconditioned))
                    throw std::overflow_error("Non-finite refined ILU output.");
            }
            return preconditioned;
        }
        if (inverse_diagonal.empty()) return input;
        for (std::size_t i = 0; i < input.size(); ++i)
            preconditioned[i] = inverse_diagonal[i] * input[i];
        return preconditioned;
    };

    std::vector<double> residual(right_hand_side.size());
    const auto compute_true_residual = [&](std::span<const double> solution) {
        detail::CsrWorkspaceAccess::multiply(matrix,solution,residual);
        for (std::size_t i = 0; i < residual.size(); ++i)
            residual[i] = right_hand_side[i] - residual[i];
    };

    std::vector<double> solution(matrix.columns(), 0.0);
    if (!initial_guess.empty()) {
        std::copy(initial_guess.begin(), initial_guess.end(), solution.begin());
    }

    compute_true_residual(solution);
    if (!all_finite(residual)) {
        throw std::overflow_error("Initial GMRES residual is non-finite.");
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
        throw std::overflow_error("Initial GMRES residual norm overflowed.");
    }

    const double convergence_threshold = std::max(
        solver_options.absolute_tolerance,
        solver_options.relative_tolerance * result.initial_residual_norm
    );
    if (!std::isfinite(convergence_threshold)) {
        throw std::invalid_argument("GMRES convergence threshold overflowed.");
    }

    if (result.residual_norm <= convergence_threshold) {
        result.solution = std::move(solution);
        result.converged = true;
        result.message = "Initial guess satisfies the convergence criterion.";
        return result;
    }

    // Retain just the Arnoldi basis and one SpMV workspace across cycles.
    // Jacobi is a fixed diagonal map, so recomputing it into one buffer for
    // the update preserves the original rounding without storing a second basis.
    const auto capacity = std::min({options.restart,matrix.columns(),solver_options.max_iterations});
    // Restart is an upper bound, not an obligation to allocate a nearly
    // full Krylov space when convergence may take only a few iterations.
    // Retain reached vectors and Hessenberg columns for reuse after restarts.
    std::vector<std::vector<double>> basis(capacity);
    std::vector<std::vector<double>> hessenberg(capacity);
    basis[0].resize(matrix.columns());
    std::vector<double> cosine(capacity), sine(capacity), transformed_rhs(capacity+1);
    std::vector<double> coefficients(capacity), work(matrix.rows()), lifted_correction;

    // Only retain a checkpoint after an optimistic happy-breakdown cycle
    // requires reliable residual replacement. Do not add an n-vector to
    // the ordinary convergent path. A failed retry must not degrade the
    // last verified solution or report a norm belonging to another field.
    std::vector<double> retry_best_solution;
    double retry_best_norm = std::numeric_limits<double>::infinity();
    const auto finish_failure = [&]() {
        if (!retry_best_solution.empty() && retry_best_norm < result.residual_norm) {
            solution = std::move(retry_best_solution);
            result.residual_norm = retry_best_norm;
        }
        result.solution = std::move(solution);
        return std::move(result);
    };

    while (result.iterations < solver_options.max_iterations) {
        // At most n independent Krylov vectors exist. Also avoid reserving
        // storage for iterations that the remaining budget cannot execute.
        const std::size_t cycle_length = std::min({
            options.restart, matrix.columns(),
            solver_options.max_iterations - result.iterations
        });
        const double cycle_start_residual_norm = result.residual_norm;
        double beta = cycle_start_residual_norm;
        if (!std::isfinite(beta) || beta == 0.0) {
            result.message = "GMRES breakdown: restart residual norm is zero or non-finite.";
            return finish_failure();
        }

        // Below the normal range even a correctly rounded physical norm may
        // lack the significant bits needed to form a unit Arnoldi vector.
        // Lift by an exact power of two, leaving headroom for projected residuals.
        const bool subnormal_cycle = std::fpclassify(beta) == FP_SUBNORMAL;
        const double lift = subnormal_cycle
            ? std::ldexp(1.0, 2 * std::numeric_limits<double>::digits) : 1.0;
        if (subnormal_cycle) {
            for (double& value : residual) value *= lift;
            beta = detail::euclidean_norm(residual);
        }
        const double projected_threshold = convergence_threshold * lift;

        for (std::size_t index = 0; index < residual.size(); ++index) {
            basis[0][index] = residual[index] / beta;
        }
        transformed_rhs[0] = beta;

        std::size_t used_iterations = 0;
        bool happy_breakdown = false;
        bool arnoldi_failure = false;

        for (std::size_t column = 0;
             column < cycle_length &&
             result.iterations < solver_options.max_iterations;
             ++column) {
            detail::CsrWorkspaceAccess::multiply(matrix,apply_preconditioner(basis[column]),work);
            if (!all_finite(work)) {
                result.message = "GMRES breakdown: Arnoldi matrix product became non-finite.";
                arnoldi_failure = true;
                break;
            }
            const double product_norm = detail::euclidean_norm(work);
            // Store the populated part of this Hessenberg column together.
            auto& column_values = hessenberg[column];
            column_values.assign(column + 2, 0.0);

            // Two-pass modified Gram-Schmidt reduces loss of orthogonality.
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t row = 0; row <= column; ++row) {
                    const double correction = dot(work, basis[row]);
                    column_values[row] += correction;

                    for (std::size_t index = 0; index < work.size(); ++index) {
                        work[index] -= correction * basis[row][index];
                    }
                }
            }

            const double next_basis_norm = detail::euclidean_norm(work);

            if (!std::isfinite(next_basis_norm) || !std::isfinite(product_norm)) {
                result.message = "GMRES breakdown: Arnoldi norm became non-finite.";
                arnoldi_failure = true;
                break;
            }

            column_values[column + 1] = next_basis_norm;
            happy_breakdown = near_zero(next_basis_norm, product_norm);

            // Apply all previously computed Givens rotations to this column.
            for (std::size_t rotation = 0; rotation < column; ++rotation) {
                const double upper =
                    cosine[rotation] * column_values[rotation] +
                    sine[rotation] * column_values[rotation + 1];
                const double lower =
                    -sine[rotation] * column_values[rotation] +
                    cosine[rotation] * column_values[rotation + 1];

                column_values[rotation] = upper;
                column_values[rotation + 1] = lower;
            }

            const double diagonal = column_values[column];
            const double subdiagonal = column_values[column + 1];
            const double rotation_norm = std::hypot(diagonal, subdiagonal);

            if (!std::isfinite(rotation_norm) || rotation_norm == 0.0) {
                result.message = "GMRES breakdown: singular Givens rotation.";
                arnoldi_failure = true;
                break;
            }

            cosine[column] = diagonal / rotation_norm;
            sine[column] = subdiagonal / rotation_norm;
            column_values[column] = rotation_norm;
            column_values[column + 1] = 0.0;

            const double rhs_value = transformed_rhs[column];
            transformed_rhs[column] = cosine[column] * rhs_value;
            transformed_rhs[column + 1] = -sine[column] * rhs_value;

            ++result.iterations;
            used_iterations = column + 1;

            if (std::abs(transformed_rhs[column + 1]) <= projected_threshold ||
                happy_breakdown) {
                break;
            }
            if (column + 1 < cycle_length) {
                auto& next_basis = basis[column + 1];
                next_basis.resize(work.size());
                for (std::size_t index = 0; index < work.size(); ++index) {
                    next_basis[index] = work[index] / next_basis_norm;
                }
            }
        }

        if (used_iterations == 0) {
            if (result.message.empty()) {
                result.message = "GMRES breakdown: no Arnoldi iteration was completed.";
            }
            return finish_failure();
        }

        // Back-substitute the upper-triangular least-squares system.
        for (std::size_t reverse = used_iterations; reverse > 0; --reverse) {
            const std::size_t row = reverse - 1;
            double value = transformed_rhs[row];
            double row_scale = 0.0;

            for (std::size_t column = row; column < used_iterations; ++column) {
                row_scale = std::max(
                    row_scale,
                    std::abs(hessenberg[column][row])
                );
                if (column > row) {
                    value -= hessenberg[column][row] * coefficients[column];
                }
            }

            if (near_zero(hessenberg[row][row], row_scale)) {
                result.message = "GMRES breakdown: singular Hessenberg least-squares system.";
                return finish_failure();
            }

            coefficients[row] = value / hessenberg[row][row];
            if (!std::isfinite(coefficients[row])) {
                result.message = "GMRES breakdown: least-squares coefficient became non-finite.";
                return finish_failure();
            }
        }

        // Accumulate a lifted correction before rounding back to physical units.
        // The ordinary path adds directly to the iterate in its original order.
        if (subnormal_cycle) lifted_correction.assign(solution.size(),0.0);
        auto& update = subnormal_cycle ? lifted_correction : solution;
        for (std::size_t column = 0; column < used_iterations; ++column) {
            const auto direction = apply_preconditioner(basis[column]);
            for (std::size_t index = 0; index < solution.size(); ++index) {
                update[index] += coefficients[column] * direction[index];
            }
        }
        if (subnormal_cycle) {
            for (std::size_t i = 0; i < solution.size(); ++i) {
                solution[i] += lifted_correction[i] / lift;
            }
        }

        if (!all_finite(solution)) {
            result.residual_norm = std::numeric_limits<double>::infinity();
            result.message = "GMRES breakdown: solution became non-finite.";
            return finish_failure();
        }

        compute_true_residual(solution);
        if (!all_finite(residual)) {
            result.residual_norm = std::numeric_limits<double>::infinity();
            result.message = "GMRES breakdown: recomputed true residual became non-finite.";
            return finish_failure();
        }

        result.residual_norm = detail::euclidean_norm(residual);
        if (!std::isfinite(result.residual_norm)) {
            result.message = "GMRES breakdown: true residual norm became non-finite.";
            return finish_failure();
        }

        if (result.residual_norm <= convergence_threshold) {
            result.solution = std::move(solution);
            result.converged = true;
            result.message = ilu ? "Converged with ILU(0)-preconditioned GMRES." : solver_options.preconditioner == PreconditionerType::Jacobi
                ? "GMRES converged with Jacobi preconditioning."
                : "GMRES converged.";
            return result;
        }

        if (!retry_best_solution.empty() && result.residual_norm < retry_best_norm) {
            retry_best_solution = solution;
            retry_best_norm = result.residual_norm;
        }

        if (arnoldi_failure) {
            result.message = "GMRES breakdown before satisfying the true-residual criterion.";
            return finish_failure();
        }
        if (happy_breakdown) {
            // An almost invariant Arnoldi subspace is not a certificate that
            // the rounded correction satisfies the physical equation. When
            // it reduced the audited residual, solve a new correction from
            // the freshly recomputed b-A*x, subject to the original budget.
            // A non-improving happy-breakdown cycle is genuine stagnation.
            if (!(result.residual_norm < cycle_start_residual_norm)) {
                result.message = "GMRES happy-breakdown restart stagnated before satisfying the true-residual criterion.";
                return finish_failure();
            }
            if (retry_best_solution.empty()) {
                retry_best_solution = solution;
                retry_best_norm = result.residual_norm;
            }
        }
    }

    result.message = "GMRES reached the maximum Arnoldi iteration count before convergence.";
    return finish_failure();
}

SolverResult solve_gmres(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const GmresOptions& options,
    const std::span<const double> initial_guess
) {
    return gmres_impl(matrix, right_hand_side, options, initial_guess, false);
}

SolverResult solve_gmres_refined_ilu0(
    const CsrMatrix& matrix,
    const std::span<const double> right_hand_side,
    const GmresOptions& options,
    const std::span<const double> initial_guess
) {
    return gmres_impl(matrix, right_hand_side, options, initial_guess, true);
}

} // namespace toxal::linalg
