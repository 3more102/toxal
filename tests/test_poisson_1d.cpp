#include "test_framework.hpp"

#include "toxal/fem/poisson_1d.hpp"

#include <stdexcept>

TOXAL_TEST(poisson_1d_matches_quadratic_analytical_solution_at_nodes) {
    toxal::fem::Poisson1DProblem problem;
    problem.length = 1.0;
    problem.elements = 12;
    problem.conductivity = 1.0;
    problem.source = [](const double) { return 2.0; };
    problem.left_value = 0.0;
    problem.right_value = 0.0;

    const auto result = toxal::fem::solve_poisson_1d(problem);

    TOXAL_REQUIRE(result.linear_solver.converged);
    TOXAL_REQUIRE(result.coordinates.size() == 13);
    TOXAL_REQUIRE(result.values.size() == 13);

    for (std::size_t index = 0; index < result.coordinates.size(); ++index) {
        const double x = result.coordinates[index];
        const double exact = x * (1.0 - x);
        TOXAL_REQUIRE_NEAR(result.values[index], exact, 1.0e-10);
    }
}

TOXAL_TEST(poisson_1d_supports_nonzero_dirichlet_values) {
    toxal::fem::Poisson1DProblem problem;
    problem.length = 2.0;
    problem.elements = 8;
    problem.conductivity = 3.0;
    problem.source = [](const double) { return 0.0; };
    problem.left_value = 2.0;
    problem.right_value = 5.0;

    const auto result = toxal::fem::solve_poisson_1d(problem);

    TOXAL_REQUIRE(result.linear_solver.converged);
    for (std::size_t index = 0; index < result.coordinates.size(); ++index) {
        const double x = result.coordinates[index];
        const double exact = 2.0 + 1.5 * x;
        TOXAL_REQUIRE_NEAR(result.values[index], exact, 1.0e-10);
    }
}

TOXAL_TEST(poisson_1d_rejects_zero_elements) {
    toxal::fem::Poisson1DProblem problem;
    problem.elements = 0;
    problem.source = [](const double) { return 1.0; };

    bool threw = false;
    try {
        static_cast<void>(toxal::fem::solve_poisson_1d(problem));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}
