#include "test_framework.hpp"

#include "toxal/nonlinear/newton_solver.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

toxal::nonlinear::NonlinearResidualFunction square_root_residual() {
    return [](const std::span<const double> x) {
        return std::vector<double>{x[0] * x[0] - 2.0};
    };
}

toxal::nonlinear::NonlinearJacobianFunction square_root_jacobian() {
    return [](const std::span<const double> x) {
        const std::vector<toxal::linalg::Triplet> entries{
            {0, 0, 2.0 * x[0]}
        };
        return toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    };
}

} // namespace

TOXAL_TEST(newton_solves_scalar_square_root_problem) {
    const std::vector<double> initial_guess{1.0};

    toxal::nonlinear::NewtonOptions options;
    options.residual_tolerance = 1.0e-12;
    options.gmres.solver.relative_tolerance = 1.0e-12;
    options.gmres.solver.absolute_tolerance = 1.0e-14;

    const auto result = toxal::nonlinear::solve_newton(
        square_root_residual(),
        square_root_jacobian(),
        initial_guess,
        options
    );

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], std::sqrt(2.0), 1.0e-10);
    TOXAL_REQUIRE(result.residual_norm <= options.residual_tolerance);
    TOXAL_REQUIRE(result.iterations > 0);
}

TOXAL_TEST(newton_backtracking_rejects_non_finite_trial_and_converges) {
    const std::vector<double> initial_guess{0.1};
    const auto guarded_residual = [](const std::span<const double> x) {
        if (x[0] > 2.0) {
            return std::vector<double>{
                std::numeric_limits<double>::infinity()
            };
        }
        return std::vector<double>{x[0] * x[0] - 2.0};
    };

    toxal::nonlinear::NewtonOptions options;
    options.residual_tolerance = 1.0e-10;
    options.gmres.solver.relative_tolerance = 1.0e-12;
    options.gmres.solver.absolute_tolerance = 1.0e-14;

    const auto result = toxal::nonlinear::solve_newton(
        guarded_residual,
        square_root_jacobian(),
        initial_guess,
        options
    );

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], std::sqrt(2.0), 1.0e-8);
}

TOXAL_TEST(newton_supports_bicgstab_for_linearized_systems) {
    const std::vector<double> initial_guess{1.0};

    toxal::nonlinear::NewtonOptions options;
    options.linear_solver = toxal::nonlinear::NewtonLinearSolver::BiCGSTAB;
    options.residual_tolerance = 1.0e-12;
    options.bicgstab.relative_tolerance = 1.0e-12;
    options.bicgstab.absolute_tolerance = 1.0e-14;

    const auto result = toxal::nonlinear::solve_newton(
        square_root_residual(),
        square_root_jacobian(),
        initial_guess,
        options
    );

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], std::sqrt(2.0), 1.0e-10);
}

TOXAL_TEST(newton_reports_singular_linearized_system) {
    const std::vector<double> initial_guess{0.0};
    const auto residual = [](const std::span<const double>) {
        return std::vector<double>{1.0};
    };
    const auto jacobian = [](const std::span<const double>) {
        const std::vector<toxal::linalg::Triplet> entries{{0, 0, 0.0}};
        return toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    };

    const auto result = toxal::nonlinear::solve_newton(
        residual,
        jacobian,
        initial_guess
    );

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.message.find("linear solve failed") != std::string::npos);
}

TOXAL_TEST(newton_rejects_residual_dimension_mismatch) {
    const std::vector<double> initial_guess{1.0, 2.0};
    const auto residual = [](const std::span<const double>) {
        return std::vector<double>{1.0};
    };
    const auto jacobian = [](const std::span<const double>) {
        const std::vector<toxal::linalg::Triplet> entries{
            {0, 0, 1.0}, {1, 1, 1.0}
        };
        return toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    };

    bool threw = false;
    try {
        static_cast<void>(toxal::nonlinear::solve_newton(
            residual,
            jacobian,
            initial_guess
        ));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(newton_matches_scaled_nonlinear_root_with_both_krylov_backends) {
    using toxal::nonlinear::NewtonLinearSolver;
    // F(x) = scale * ((x / unit)^2 - 2). Change the equation units alone,
    // then also the units of the unknown. The unscaled equation is the control.
    for (const auto& [equation_exp, unknown_exp] : {
             std::pair{-660, 0}, {-660, -660}, {0, 0}, {660, 0}, {660, 660}}) {
        const double scale = std::ldexp(1.0, equation_exp);
        const double unit = std::ldexp(1.0, unknown_exp);
        const auto residual = [=](std::span<const double> x) {
            const double y = x[0] / unit;
            return std::vector<double>{scale * (y * y - 2.0)};
        };
        const auto jacobian = [=](std::span<const double> x) {
            const double slope = (scale / unit) * (2.0 * (x[0] / unit));
            return toxal::linalg::CsrMatrix::from_triplets(1, 1, {{0, 0, slope}});
        };
        for (const auto backend : {NewtonLinearSolver::GMRES, NewtonLinearSolver::BiCGSTAB}) {
            toxal::nonlinear::NewtonOptions options;
            options.linear_solver = backend;
            options.residual_tolerance = scale * 1.0e-12;
            options.step_tolerance = 0.0;
            options.gmres.solver.absolute_tolerance = 0.0;
            options.bicgstab.absolute_tolerance = 0.0;

            // At y = 1/8 the full Newton step overshoots and requires damping.
            const auto result = toxal::nonlinear::solve_newton(
                residual, jacobian, std::vector<double>{0.125 * unit}, options);
            TOXAL_REQUIRE(result.converged && result.iterations > 1);
            TOXAL_REQUIRE(result.last_linear_solve.converged);
            const double y = result.solution[0] / unit;
            TOXAL_REQUIRE_NEAR(y, std::sqrt(2.0), 1.0e-12);
            TOXAL_REQUIRE_NEAR(result.initial_residual_norm / scale, 2.0 - 0.125 * 0.125, 1e-15);
            TOXAL_REQUIRE_NEAR(result.residual_norm / scale, std::abs(y * y - 2.0), 1e-15);
        }
    }
}

TOXAL_TEST(newton_rejects_a_trial_that_cannot_change_the_represented_iterate) {
    // Below 2^52 the adjacent value is 0.5 away. A proposed -0.25
    // step rounds back to the initial value, even before backtracking.
    const double initial = std::ldexp(1.0, 52);
    std::size_t evaluations = 0;
    const auto f = [&](std::span<const double> x) {
        ++evaluations;
        return std::vector<double>{(x[0] - initial) + 0.25};
    };
    const auto j = [](std::span<const double>) {
        return toxal::linalg::CsrMatrix::from_triplets(1, 1, {{0, 0, 1.0}});
    };
    toxal::nonlinear::NewtonOptions opts;
    opts.armijo_constant = 1e-20; // 1-c*t rounds to 1 for every trial.
    opts.step_tolerance = 0.0;
    opts.max_iterations = 5;
    const auto result =
        toxal::nonlinear::solve_newton(f, j, std::vector<double>{initial}, opts);
    TOXAL_REQUIRE(!result.converged && result.iterations == 0);
    TOXAL_REQUIRE(result.solution[0] == initial && result.last_step_norm == 0);
    TOXAL_REQUIRE(result.residual_norm == 0.25 && evaluations == 1);
    TOXAL_REQUIRE(result.message.find("no representable") != std::string::npos);
}

TOXAL_TEST(newton_reports_the_norm_of_the_realized_rounded_step) {
    const double offset = std::ldexp(1.0, 52);
    const auto f = [=](std::span<const double> x) {
        const double y = x[0] - offset;
        return std::vector<double>{y + 0.5 * y * y};
    };
    const auto j = [=](std::span<const double> x) {
        return toxal::linalg::CsrMatrix::from_triplets(1, 1, {{0, 0, 1.0 + (x[0] - offset)}});
    };
    const auto result =
        toxal::nonlinear::solve_newton(f, j, std::vector<double>{offset + 1.0});
    TOXAL_REQUIRE(result.converged && result.iterations == 1);
    TOXAL_REQUIRE(result.solution[0] == offset && result.residual_norm == 0.0);
    TOXAL_REQUIRE_NEAR(result.last_linear_solve.solution[0], -0.75, 1e-15);
    TOXAL_REQUIRE(result.last_step_norm == 1.0);
}

TOXAL_TEST(newton_small_step_threshold_survives_an_unrepresentable_solution_norm) {
    const auto f = [](std::span<const double> x) {
        return std::vector<double>{0.0, 0.0, x[2] * x[2] - 2.0};
    };
    const auto j = [](std::span<const double> x) {
        return toxal::linalg::CsrMatrix::from_triplets(
            3, 3, {{0, 0, 1.0}, {1, 1, 1.0}, {2, 2, 2.0 * x[2]}});
    };
    toxal::nonlinear::NewtonOptions opts;
    opts.residual_tolerance = 1.0e-12;
    opts.step_tolerance = 1.0e-321;
    const auto result = toxal::nonlinear::solve_newton(
        f, j, std::vector<double>{1.4e308, -1.4e308, 1.0}, opts);
    TOXAL_REQUIRE(result.converged && result.iterations > 1);
    TOXAL_REQUIRE(result.solution[0] == 1.4e308 && result.solution[1] == -1.4e308);
    TOXAL_REQUIRE_NEAR(result.solution[2], std::sqrt(2.0), 1e-12);
    TOXAL_REQUIRE(result.residual_norm <= opts.residual_tolerance);
}
