#include "test_framework.hpp"

#include "toxal/linalg/gmres.hpp"

#include <cmath>
#include <limits>
#include <utility>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

toxal::linalg::CsrMatrix make_nonsymmetric_matrix() {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, -2.0}, {1, 1, 3.0}, {1, 2, 1.0},
        {2, 1, 1.0}, {2, 2, 2.0}
    };
    return toxal::linalg::CsrMatrix::from_triplets(3, 3, entries);
}

} // namespace

TOXAL_TEST(gmres_solves_nonsymmetric_system) {
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};

    toxal::linalg::GmresOptions options;
    options.restart = 3;
    options.solver.relative_tolerance = 1.0e-12;
    options.solver.absolute_tolerance = 1.0e-14;

    const auto result = toxal::linalg::solve_gmres(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[2], -1.0, 1.0e-10);
    TOXAL_REQUIRE(result.residual_norm < 1.0e-10);

    const auto product = matrix.multiply(result.solution);
    const double true_residual = std::sqrt(
        (rhs[0] - product[0]) * (rhs[0] - product[0]) +
        (rhs[1] - product[1]) * (rhs[1] - product[1]) +
        (rhs[2] - product[2]) * (rhs[2] - product[2])
    );
    TOXAL_REQUIRE_NEAR(result.residual_norm, true_residual, 1.0e-14);
}

TOXAL_TEST(gmres_restarts_krylov_subspace_and_converges) {
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};

    toxal::linalg::GmresOptions options;
    options.restart = 2;
    options.solver.max_iterations = 50;
    options.solver.relative_tolerance = 1.0e-10;
    options.solver.absolute_tolerance = 1.0e-12;

    const auto result = toxal::linalg::solve_gmres(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.iterations > options.restart);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1.0e-8);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1.0e-8);
    TOXAL_REQUIRE_NEAR(result.solution[2], -1.0, 1.0e-8);
}

TOXAL_TEST(gmres_supports_jacobi_preconditioning) {
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};

    toxal::linalg::GmresOptions options;
    options.restart = 3;
    options.solver.relative_tolerance = 1.0e-12;
    options.solver.absolute_tolerance = 1.0e-14;
    options.solver.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    const auto result = toxal::linalg::solve_gmres(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1.0e-10);
    TOXAL_REQUIRE_NEAR(result.solution[2], -1.0, 1.0e-10);
    TOXAL_REQUIRE(result.message.find("Jacobi") != std::string::npos);
}

TOXAL_TEST(gmres_rejects_zero_jacobi_diagonal) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 1, 1.0},
        {1, 0, 1.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{1.0, 1.0};

    toxal::linalg::GmresOptions options;
    options.solver.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_gmres(matrix, rhs, options));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(gmres_rejects_zero_restart_length) {
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};

    toxal::linalg::GmresOptions options;
    options.restart = 0;

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_gmres(matrix, rhs, options));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(gmres_reports_iteration_limit_without_claiming_convergence) {
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};

    toxal::linalg::GmresOptions options;
    options.restart = 1;
    options.solver.max_iterations = 1;
    options.solver.relative_tolerance = 1.0e-14;
    options.solver.absolute_tolerance = 1.0e-16;

    const auto result = toxal::linalg::solve_gmres(matrix, rhs, options);

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("maximum") != std::string::npos);
}

TOXAL_TEST(gmres_preserves_solution_and_true_residual_across_binary_scales) {
    using namespace toxal::linalg;
    // Exact solution of the nonsymmetric stencil is amplitude * (1, 2, -1).
    // Change the excitation and the units of the entire equation independently.
    for (const auto& [matrix_exp, solution_exp] : {
             std::pair{0, -660}, {0, 0}, {0, 660}, {-660, 0}, {660, 0}}) {
        const double a = std::ldexp(1.0, matrix_exp);
        const double amplitude = std::ldexp(1.0, solution_exp);
        const auto matrix = CsrMatrix::from_triplets(3, 3, {
            {0, 0, 4*a}, {0, 1, a}, {1, 0, -2*a}, {1, 1, 3*a},
            {1, 2, a}, {2, 1, a}, {2, 2, 2*a}});
        const double load = a * amplitude;
        const std::vector<double> rhs{6*load, 3*load, 0};
        const std::vector<double> guess{0.5*amplitude, 0.0, 0.0};
        for (auto pc : {PreconditionerType::None, PreconditionerType::Jacobi}) {
            GmresOptions options;
            options.restart = 2;
            options.solver.relative_tolerance = 1e-12;
            options.solver.absolute_tolerance = 0;
            options.solver.preconditioner = pc;
            const auto r = solve_gmres(matrix, rhs, options, guess);
            TOXAL_REQUIRE(r.converged && r.iterations > options.restart);
            const double x = r.solution[0] / amplitude;
            const double y = r.solution[1] / amplitude;
            const double z = r.solution[2] / amplitude;
            TOXAL_REQUIRE_NEAR(x, 1, 4e-12);
            TOXAL_REQUIRE_NEAR(y, 2, 4e-12);
            TOXAL_REQUIRE_NEAR(z, -1, 4e-12);
            const double initial = std::hypot(4.0, 4.0);
            const double residual = std::hypot(6-(4*x+y), 3-(-2*x+3*y+z), y+2*z);
            TOXAL_REQUIRE_NEAR(r.initial_residual_norm / load, initial, 2e-15);
            TOXAL_REQUIRE_NEAR(r.residual_norm / load, residual, 3e-15);
            TOXAL_REQUIRE(residual <= options.solver.relative_tolerance * initial);
        }
    }
}

TOXAL_TEST(gmres_preserves_absolute_tolerance_and_true_norm_overflow) {
    using namespace toxal::linalg;
    const auto identity = CsrMatrix::from_triplets(2, 2, {{0,0,1}, {1,1,1}});
    const std::vector<double> tiny{3e-200, 4e-200};
    GmresOptions opts;
    opts.solver.relative_tolerance = 0;
    opts.solver.absolute_tolerance = 6e-200;
    const auto accepted = solve_gmres(identity, tiny, opts);
    TOXAL_REQUIRE(accepted.converged && accepted.iterations == 0);
    TOXAL_REQUIRE_NEAR(accepted.residual_norm / 1e-200, 5, 2e-15);
    opts.solver.absolute_tolerance = 4e-200;
    const auto solved = solve_gmres(identity, tiny, opts);
    TOXAL_REQUIRE(solved.converged && solved.iterations == 1);
    // Each component and its identity solution are exactly representable;
    // the physical norm rounds to one unit of the subnormal grid.
    const double unit = std::numeric_limits<double>::denorm_min();
    opts.solver.absolute_tolerance = 0;
    opts.solver.relative_tolerance = 1e-8;
    const std::vector<double> subnormal{unit, unit};
    const auto exact = solve_gmres(identity, subnormal, opts);
    TOXAL_REQUIRE(exact.converged && exact.iterations == 1);
    TOXAL_REQUIRE(exact.solution == subnormal && exact.residual_norm == 0);

    const double big = std::numeric_limits<double>::max();
    bool rejected = false;
    try {
        (void)solve_gmres(identity, std::vector<double>{big, big}, opts);
    } catch (const std::overflow_error&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(gmres_bounds_workspace_by_matrix_dimension) {
    using namespace toxal::linalg;
    const auto matrix = make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0, 3.0, 0.0};
    GmresOptions options;
    options.restart = std::numeric_limits<std::size_t>::max();
    options.solver.max_iterations = std::numeric_limits<std::size_t>::max();
    options.solver.relative_tolerance = 1e-12;
    options.solver.absolute_tolerance = 0.0;
    const auto result = solve_gmres(matrix, rhs, options);
    TOXAL_REQUIRE(result.converged && result.iterations <= matrix.rows());
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0, 1e-12);
    TOXAL_REQUIRE_NEAR(result.solution[1], 2.0, 1e-12);
    TOXAL_REQUIRE_NEAR(result.solution[2], -1.0, 1e-12);
    TOXAL_REQUIRE(result.residual_norm < 1e-11);
}

TOXAL_TEST(gmres_recycled_workspace_preserves_short_final_cycle_residual) {
    using namespace toxal::linalg;
    const auto matrix=make_nonsymmetric_matrix();
    const std::vector<double> rhs{6.0,3.0,0.0};
    const std::vector<double> guess{0.5,-0.5,0.25};
    for (const auto pc : {PreconditionerType::None,PreconditionerType::Jacobi}) {
        GmresOptions opts{{3,1e-13,0.0,pc},2};
        const auto result=solve_gmres(matrix,rhs,opts,guess);
        TOXAL_REQUIRE(!result.converged && result.iterations==3);
        const auto& x=result.solution;
        const auto ref=std::hypot(6-(4*x[0]+x[1]),3-(-2*x[0]+3*x[1]+x[2]),x[1]+2*x[2]);
        TOXAL_REQUIRE_NEAR(result.residual_norm,ref,1e-14);
        TOXAL_REQUIRE(ref>1e-8);
        opts.solver.max_iterations=50;
        const auto converged=solve_gmres(matrix,rhs,opts,guess);
        TOXAL_REQUIRE(converged.converged && converged.iterations>3);
        TOXAL_REQUIRE_NEAR(converged.solution[0],1.0,1e-11);
        TOXAL_REQUIRE_NEAR(converged.solution[1],2.0,1e-11);
        TOXAL_REQUIRE_NEAR(converged.solution[2],-1.0,1e-11);
    }
}

TOXAL_TEST(gmres_stops_on_the_first_needed_direction_with_a_large_restart_limit) {
    using namespace toxal::linalg;
    constexpr std::size_t n=256;
    std::vector<Triplet> entries;
    std::vector<double> rhs(n,0.);
    for (std::size_t i=0;i<n;++i) {
        const auto scale=i%2==0?2.:4.;
        entries.push_back({i,i,scale});
        if (i+1<n) entries.push_back({i,i+1,.5});
    }
    const auto matrix=CsrMatrix::from_triplets(n,n,entries);
    // Select a single first basis direction equal to an eigenvector (e_0).
    rhs[0]=2.;
    for (const auto pc : {PreconditionerType::None,PreconditionerType::Jacobi}) {
        const auto r=solve_gmres(matrix,rhs,GmresOptions{{300,1e-13,0.,pc},n});
        TOXAL_REQUIRE(r.converged && r.iterations==1);
        TOXAL_REQUIRE_NEAR(r.residual_norm,0.,0.);
        TOXAL_REQUIRE_NEAR(r.solution[0],1.,0.);
        for (std::size_t i=1;i<n;++i) TOXAL_REQUIRE_NEAR(r.solution[i],0.,0.);
    }
}

TOXAL_TEST(gmres_does_not_report_stale_residual_after_unrepresentable_iterate) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0, 0, 0.5}});
    GmresOptions options;
    options.restart = 1;
    options.solver.relative_tolerance = 1e-12;
    options.solver.absolute_tolerance = 0.;
    options.solver.preconditioner = PreconditionerType::Jacobi;

    // Right Jacobi makes the one-dimensional operator A M^-1 equal to 1.
    // The least-squares coefficient is finite, but M^-1 then doubles it.
    const auto failed = solve_gmres(matrix, std::vector<double>{1e308}, options);
    TOXAL_REQUIRE(!failed.converged && failed.iterations == 1);
    TOXAL_REQUIRE(failed.initial_residual_norm == 1e308);
    TOXAL_REQUIRE(!std::isfinite(failed.solution[0]));
    TOXAL_REQUIRE(failed.residual_norm == std::numeric_limits<double>::infinity());
    TOXAL_REQUIRE(failed.message.find("solution became non-finite") != std::string::npos);

    const auto healthy = solve_gmres(matrix, std::vector<double>{4e307}, options);
    TOXAL_REQUIRE(healthy.converged && healthy.iterations == 1);
    TOXAL_REQUIRE(healthy.solution[0] == 8e307 && healthy.residual_norm == 0.);

    // Before any iterate is published, the no-Jacobi solve instead overflows
    // its least-squares coefficient. The old iterate and its norm are valid.
    options.solver.preconditioner = PreconditionerType::None;
    const auto before_update = solve_gmres(matrix, std::vector<double>{1e308}, options);
    TOXAL_REQUIRE(!before_update.converged && before_update.iterations == 1);
    TOXAL_REQUIRE(before_update.solution[0] == 0. && before_update.residual_norm == 1e308);
    TOXAL_REQUIRE(before_update.message.find("least-squares coefficient") != std::string::npos);
}

TOXAL_TEST(gmres_reports_overflow_in_true_residual_for_finite_iterate) {
    using namespace toxal::linalg;
    // The rounded quotient is finite, but multiplying that quotient by the
    // scalar again rounds above DBL_MAX. The norm must not stay at DBL_MAX.
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0, 0, 1.0 + 1.0/512.0}});
    const double limit = std::numeric_limits<double>::max();
    const auto r = solve_gmres(
        matrix, std::vector<double>{limit},
        GmresOptions{{10, 1e-12, 0., PreconditionerType::None}, 1}
    );
    TOXAL_REQUIRE(!r.converged && r.iterations == 1);
    TOXAL_REQUIRE(std::isfinite(r.solution[0]));
    TOXAL_REQUIRE(std::isinf(matrix.multiply(r.solution)[0]));
    TOXAL_REQUIRE(r.initial_residual_norm == limit);
    TOXAL_REQUIRE(r.residual_norm == std::numeric_limits<double>::infinity());
    TOXAL_REQUIRE(r.message.find("recomputed true residual became non-finite") != std::string::npos);
}

TOXAL_TEST(gmres_restarts_from_true_residual_after_optimistic_happy_breakdown) {
    using namespace toxal::linalg;
    const auto A=CsrMatrix::from_triplets(2,2,{{0,0,2.25},{0,1,-1},{1,0,-1.25},{1,1,2.25}});
    const std::vector<double> expected{1.,1.125};
    const auto b=A.multiply(expected);
    GmresOptions opt;opt.restart=2;opt.solver.max_iterations=2;
    opt.solver.relative_tolerance=2e-16;opt.solver.absolute_tolerance=0.;
    const auto limited=solve_gmres(A,b,opt);
    TOXAL_REQUIRE(!limited.converged && limited.iterations==2);
    opt.solver.max_iterations=8;
    const auto recovered=solve_gmres(A,b,opt);
    TOXAL_REQUIRE(recovered.converged);
    TOXAL_REQUIRE(recovered.iterations>2 && recovered.iterations<=8);
    TOXAL_REQUIRE(recovered.residual_norm==0.);
    TOXAL_REQUIRE_NEAR(recovered.solution[0],1.,1e-15);
    TOXAL_REQUIRE_NEAR(recovered.solution[1],1.125,1e-15);
}

TOXAL_TEST(gmres_happy_breakdown_stagnation_retains_best_audited_field) {
    using namespace toxal::linalg;
    const auto A=CsrMatrix::from_triplets(3,3,{{0,0,3},{0,1,-1},{1,0,-2},{1,1,3},{1,2,-1},{2,1,-2},{2,2,3}});
    const std::vector<double> expected{1.,1.125,1.25};
    const auto b=A.multiply(expected);
    GmresOptions opt;opt.restart=3;opt.solver.max_iterations=3;
    opt.solver.relative_tolerance=5e-17;opt.solver.absolute_tolerance=0.;
    const auto prior=solve_gmres(A,b,opt);
    opt.solver.max_iterations=12;
    const auto tried=solve_gmres(A,b,opt);
    TOXAL_REQUIRE(!prior.converged && !tried.converged);
    TOXAL_REQUIRE(tried.iterations>3 && tried.iterations<=12);
    TOXAL_REQUIRE(tried.residual_norm<=prior.residual_norm);
    const auto product=A.multiply(tried.solution);
    TOXAL_REQUIRE_NEAR(tried.residual_norm,std::hypot(b[0]-product[0],b[1]-product[1],b[2]-product[2]),1e-29);
    TOXAL_REQUIRE(tried.message.find("stagnated")!=std::string::npos);
}

TOXAL_TEST(gmres_happy_breakdown_preserves_budget_and_inconsistent_system_nonconvergence) {
    using namespace toxal::linalg;
    const auto A=CsrMatrix::from_triplets(2,2,{{0,0,1.}});
    const std::vector<double> b{1.,1.};
    GmresOptions opt;opt.restart=2;opt.solver.max_iterations=8;
    opt.solver.relative_tolerance=1e-12;opt.solver.absolute_tolerance=0.;
    const auto r=solve_gmres(A,b,opt);
    TOXAL_REQUIRE(!r.converged && r.iterations<=8);
    const auto product=A.multiply(r.solution);
    TOXAL_REQUIRE_NEAR(r.residual_norm,std::hypot(b[0]-product[0],b[1]-product[1]),1e-12);
    TOXAL_REQUIRE(r.residual_norm>=1.);
}

TOXAL_TEST(refined_ilu0_requires_ilu_and_accepts_both_factor_modes) {
    using namespace toxal::linalg;
    const auto a = make_nonsymmetric_matrix();
    const std::vector<double> x{1, 2, -1};
    const auto rhs = a.multiply(x);
    GmresOptions options{};
    bool rejected = false;
    try { (void)solve_gmres_refined_ilu0(a, rhs, options); }
    catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);
    for (auto mode : {PreconditionerType::IncompleteLu0,
                      PreconditionerType::SafeguardedIncompleteLu0}) {
        options.solver.preconditioner = mode;
        const auto r = solve_gmres_refined_ilu0(a, rhs, options);
        TOXAL_REQUIRE(r.converged);
        TOXAL_REQUIRE(r.iterations == 1);
        TOXAL_REQUIRE(solve_gmres_refined_ilu0(a, rhs, options, x).iterations == 0);
        for (std::size_t i = 0; i < x.size(); ++i)
            TOXAL_REQUIRE_NEAR(r.solution[i], x[i], 1e-12);
    }
}
