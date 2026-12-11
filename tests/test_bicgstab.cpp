#include "test_framework.hpp"

#include "toxal/linalg/bicgstab.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

TOXAL_TEST(bicgstab_solves_nonsymmetric_system) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, -2.0}, {1, 1, 3.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{6.0, 4.0};

    toxal::linalg::SolverOptions options;
    options.relative_tolerance = 1.0e-12;
    options.absolute_tolerance = 1.0e-14;

    const auto result = toxal::linalg::solve_bicgstab(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1.0e-10);
    TOXAL_REQUIRE(result.residual_norm < 1.0e-10);

    const auto product = matrix.multiply(result.solution);
    const double true_residual = std::hypot(
        rhs[0] - product[0],
        rhs[1] - product[1]
    );
    TOXAL_REQUIRE_NEAR(result.residual_norm, true_residual, 1.0e-14);
}

TOXAL_TEST(bicgstab_solves_nonsymmetric_system_with_jacobi_preconditioning) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, -2.0}, {1, 1, 3.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{6.0, 4.0};

    toxal::linalg::SolverOptions options;
    options.relative_tolerance = 1.0e-12;
    options.absolute_tolerance = 1.0e-14;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    const auto result = toxal::linalg::solve_bicgstab(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1.0e-10);
    TOXAL_REQUIRE(result.message.find("Jacobi") != std::string::npos);
}

TOXAL_TEST(bicgstab_rejects_zero_jacobi_diagonal) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 1, 1.0},
        {1, 0, 1.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{1.0, 1.0};

    toxal::linalg::SolverOptions options;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_bicgstab(matrix, rhs, options));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(bicgstab_reports_iteration_limit_without_claiming_convergence) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, -2.0}, {1, 1, 3.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{6.0, 4.0};

    toxal::linalg::SolverOptions options;
    options.max_iterations = 1;
    options.relative_tolerance = 1.0e-14;
    options.absolute_tolerance = 1.0e-16;

    const auto result = toxal::linalg::solve_bicgstab(matrix, rhs, options);

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("maximum iteration") != std::string::npos);
}

TOXAL_TEST(bicgstab_rejects_dimension_mismatch) {
    const std::vector<toxal::linalg::Triplet> entries{{0, 0, 1.0}};
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    const std::vector<double> rhs{1.0, 2.0};

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_bicgstab(matrix, rhs));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(bicgstab_preserves_nonsymmetric_solution_across_binary_scales) {
    using namespace toxal::linalg;
    SolverOptions options;
    options.absolute_tolerance = 0.0;
    options.relative_tolerance = 1.0e-12;

    // [[4,1],[-2,3]] (1,2)^T = (6,4)^T. Vary the load alone and
    // the entire equation; in each case start from a nonzero physical guess.
    for (int exponent : {-1000, -660, -540, 0, 60, 540, 660, 1000}) {
        const double load_scale = std::scalbn(1.0, exponent);
        for (double matrix_scale : {1.0, load_scale}) {
            const double field_scale = load_scale / matrix_scale;
            const auto matrix = CsrMatrix::from_triplets(2, 2, {
                {0, 0, 4.0 * matrix_scale}, {0, 1, matrix_scale},
                {1, 0, -2.0 * matrix_scale}, {1, 1, 3.0 * matrix_scale}
            });
            const std::vector<double> rhs{6.0 * load_scale, 4.0 * load_scale};
            const std::vector<double> initial{0.5 * field_scale, -0.5 * field_scale};
            for (auto method : {PreconditionerType::None, PreconditionerType::Jacobi}) {
                options.preconditioner = method;
                const auto result = solve_bicgstab(matrix, rhs, options, initial);
                TOXAL_REQUIRE(result.converged);
                TOXAL_REQUIRE(result.iterations > 0);
                const double x = result.solution[0] / field_scale;
                const double y = result.solution[1] / field_scale;
                TOXAL_REQUIRE_NEAR(x, 1.0, 1.0e-12);
                TOXAL_REQUIRE_NEAR(y, 2.0, 1.0e-12);
                TOXAL_REQUIRE_NEAR(result.initial_residual_norm / load_scale,
                                  std::hypot(4.5, 6.5), 2.0e-15);
                const double residual = std::hypot(6.0 - (4.0 * x + y), 4.0 - (-2.0 * x + 3.0 * y));
                TOXAL_REQUIRE_NEAR(result.residual_norm / load_scale, residual, 2.0e-15);
                TOXAL_REQUIRE(residual <= options.relative_tolerance * std::hypot(4.5, 6.5));

                const auto repeat = solve_bicgstab(matrix, rhs, options, initial);
                TOXAL_REQUIRE(repeat.solution == result.solution);
                TOXAL_REQUIRE(repeat.iterations == result.iterations);
                TOXAL_REQUIRE(repeat.residual_norm == result.residual_norm);
            }
        }
    }
}

TOXAL_TEST(bicgstab_confirms_recurrence_convergence_after_residual_replacement) {
    using namespace toxal::linalg;
    const double scale = std::scalbn(1.0, -660);
    const auto matrix = CsrMatrix::from_triplets(2, 2, {
        {0, 0, 4.0 * scale}, {0, 1, scale}, {1, 0, -2.0 * scale}, {1, 1, 3.0 * scale}
    });
    const std::vector<double> rhs{6.0 * scale, 4.0 * scale};
    SolverOptions options;
    options.absolute_tolerance = 0.0;
    options.relative_tolerance = 1.0e-30;
    options.max_iterations = 32;
    // This dyadic load admits a zero residual. Roundoff can make the
    // recursive residual meet the target before the returned field does.
    const auto result = solve_bicgstab(matrix, rhs, options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.iterations > 0);
    const double x = result.solution[0], y = result.solution[1];
    TOXAL_REQUIRE(4.0 * x + y == 6.0);
    TOXAL_REQUIRE(-2.0 * x + 3.0 * y == 4.0);
    TOXAL_REQUIRE(result.residual_norm == 0.0);
}

TOXAL_TEST(bicgstab_preserves_genuine_breakdown_across_scales) {
    using namespace toxal::linalg;
    SolverOptions options;
    options.absolute_tolerance = 0.0;
    for (int exponent : {-660, 0, 660}) {
        const double scale = std::scalbn(1.0, exponent);
        const std::vector<double> rhs{scale, 0.0};
        // A nonsingular system can still break down: after alpha, s is
        // parallel to e2 while A*s is parallel to e1, so omega is zero.
        const auto matrix = CsrMatrix::from_triplets(2, 2, {
            {0, 0, scale}, {0, 1, 2.0 * scale}, {1, 0, -scale}
        });
        const auto result = solve_bicgstab(matrix, rhs, options);
        TOXAL_REQUIRE(!result.converged);
        TOXAL_REQUIRE(result.message.find("orthogonal") != std::string::npos);
        TOXAL_REQUIRE(result.initial_residual_norm == scale);

        const auto zero = CsrMatrix::from_triplets(2, 2, {});
        const auto singular = solve_bicgstab(zero, rhs, options);
        TOXAL_REQUIRE(!singular.converged);
        TOXAL_REQUIRE(singular.iterations == 0);
    }
}

TOXAL_TEST(bicgstab_rejects_unrepresentable_initial_residual_norm) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {{0, 0, 1.0}, {1, 1, 1.0}});
    const std::vector<double> rhs(2, std::numeric_limits<double>::max());
    bool threw = false;
    try {
        static_cast<void>(solve_bicgstab(matrix, rhs));
    } catch (const std::overflow_error&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(bicgstab_reports_explicit_residual_at_iteration_cap) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {
        {0, 0, 4.0}, {0, 1, 1.0}, {1, 0, -2.0}, {1, 1, 3.0}
    });
    // The small Krylov correction is rounded when added to this large guess.
    constexpr double scale = 0x1p50;
    const std::vector<double> guess{scale, scale};
    const std::vector<double> rhs{5.0 * scale + 1.0, scale + 1.0};
    const SolverOptions options{1, 0.0, 0.125};
    const auto result = solve_bicgstab(matrix, rhs, options, guess);

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("maximum iteration") != std::string::npos);
    const auto ax = matrix.multiply(result.solution);
    const double physical_norm = std::hypot(rhs[0] - ax[0], rhs[1] - ax[1]);
    TOXAL_REQUIRE_NEAR(physical_norm, 1.0, 0.0);
    TOXAL_REQUIRE_NEAR(result.residual_norm, physical_norm, 0.0);
}

TOXAL_TEST(bicgstab_accepts_true_convergence_at_iteration_cap) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {
        {0, 0, 4.0}, {0, 1, 1.0}, {1, 0, -2.0}, {1, 1, 3.0}
    });
    constexpr double scale = 0x1p50;
    const std::vector<double> guess{scale, scale};
    // Expands independently from the exactly representable solution
    // (scale + 0.5, scale + 1.0).
    const std::vector<double> rhs{5.0 * scale + 3.0, scale + 2.0};
    const SolverOptions options{1, 0.0, 0.125};
    const auto result = solve_bicgstab(matrix, rhs, options, guess);

    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], scale + 0.5, 0.0);
    TOXAL_REQUIRE_NEAR(result.solution[1], scale + 1.0, 0.0);
    TOXAL_REQUIRE_NEAR(result.residual_norm, 0.0, 0.0);
}

TOXAL_TEST(bicgstab_reports_physical_residual_after_recurrence_breakdown) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(3, 3, {
        {0, 0, -4.0}, {0, 1, -1.0}, {0, 2, -3.0},
        {1, 0, 3.0}, {1, 1, -1.0},
        {2, 1, -2.0}, {2, 2, -2.0}
    });
    constexpr double k = 0x1p50;
    const std::vector<double> guess(3, k);
    const std::vector<double> rhs{-8.0 * k - 4.0, 2.0 * k + 5.0, -4.0 * k - 1.0};
    const auto result = solve_bicgstab(matrix, rhs, SolverOptions{30, 0.0, 0.01}, guess);
    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.iterations == 4);
    TOXAL_REQUIRE(result.message.find("breakdown: rho") != std::string::npos);
    TOXAL_REQUIRE((result.solution == std::vector<double>{k + 4.0, k + 6.25, k - 6.0}));
    // The rounded physical row products for this returned field leave
    // residual (0, -1, -1). The recursive estimate is only 0.9.
    TOXAL_REQUIRE_NEAR(result.residual_norm, std::sqrt(2.0), 1.0e-15);
}

TOXAL_TEST(bicgstab_reports_infinite_residual_for_unrepresentable_iterate) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0, 0, 0x1p-1000}});
    const std::vector<double> rhs{0x1p1000};
    const auto result = solve_bicgstab(matrix, rhs, SolverOptions{1, 1.0e-12, 0.0});
    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("non-finite") != std::string::npos);
    TOXAL_REQUIRE(result.residual_norm == std::numeric_limits<double>::infinity());
}
