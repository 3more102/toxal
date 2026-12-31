#include "test_framework.hpp"

#include "toxal/linalg/conjugate_gradient.hpp"
#include "../src/linalg/shared_matrix_cg_cache.hpp"

#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

TOXAL_TEST(conjugate_gradient_solves_small_spd_system) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, 1.0}, {1, 1, 3.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> rhs{1.0, 2.0};

    toxal::linalg::SolverOptions options;
    options.relative_tolerance = 1.0e-12;
    options.absolute_tolerance = 1.0e-14;

    const auto result = toxal::linalg::solve_conjugate_gradient(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.iterations > 0);
    TOXAL_REQUIRE_NEAR(result.solution[0], 1.0 / 11.0, 1.0e-11);
    TOXAL_REQUIRE_NEAR(result.solution[1], 7.0 / 11.0, 1.0e-11);
    TOXAL_REQUIRE(result.residual_norm < 1.0e-10);

    const auto product = matrix.multiply(result.solution);
    const double true_residual =
        std::hypot(rhs[0] - product[0], rhs[1] - product[1]);
    TOXAL_REQUIRE_NEAR(result.residual_norm, true_residual, 1.0e-14);
}

TOXAL_TEST(conjugate_gradient_jacobi_preconditioner_solves_scaled_diagonal_system) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 1.0},
        {1, 1, 100.0},
        {2, 2, 10000.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(3, 3, entries);
    const std::vector<double> rhs{1.0, 100.0, 10000.0};

    toxal::linalg::SolverOptions options;
    options.relative_tolerance = 1.0e-12;
    options.absolute_tolerance = 1.0e-14;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    const auto result = toxal::linalg::solve_conjugate_gradient(matrix, rhs, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("Jacobi") != std::string::npos);
    for (const double value : result.solution) {
        TOXAL_REQUIRE_NEAR(value, 1.0, 1.0e-12);
    }
    TOXAL_REQUIRE(result.residual_norm < 1.0e-12);
}

TOXAL_TEST(conjugate_gradient_jacobi_preconditioner_rejects_non_positive_diagonal) {
    const std::vector<toxal::linalg::Triplet> entries{{0, 0, 0.0}};
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    const std::vector<double> rhs{1.0};

    toxal::linalg::SolverOptions options;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_conjugate_gradient(matrix, rhs, options));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(conjugate_gradient_reports_non_positive_curvature) {
    const std::vector<toxal::linalg::Triplet> entries{{0, 0, -1.0}};
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    const std::vector<double> rhs{1.0};

    const auto result = toxal::linalg::solve_conjugate_gradient(matrix, rhs);

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.message.find("breakdown") != std::string::npos);
}

TOXAL_TEST(conjugate_gradient_rejects_dimension_mismatch) {
    const std::vector<toxal::linalg::Triplet> entries{{0, 0, 1.0}};
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(1, 1, entries);
    const std::vector<double> rhs{1.0, 2.0};

    bool threw = false;
    try {
        static_cast<void>(toxal::linalg::solve_conjugate_gradient(matrix, rhs));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(conjugate_gradient_does_not_falsely_converge_on_tiny_relative_rhs) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {
        {0,0,4.0}, {0,1,1.0}, {1,0,1.0}, {1,1,3.0}});
    const std::array expected{1e-200, 2e-200};
    const auto rhs = matrix.multiply(expected);
    for (const auto preconditioner : std::array{
             PreconditionerType::None, PreconditionerType::Jacobi}) {
        SolverOptions options;
        options.preconditioner = preconditioner;
        options.absolute_tolerance = 0.0; // Require scale-independent relative accuracy.
        options.relative_tolerance = 1e-11;
        const auto result = solve_conjugate_gradient(matrix, rhs, options);
        TOXAL_REQUIRE(result.converged && result.iterations > 0);
        TOXAL_REQUIRE(result.initial_residual_norm > 1e-200);
        for (std::size_t i = 0; i < 2; ++i) {
            TOXAL_REQUIRE(std::abs(result.solution[i] / expected[i] - 1.0) < 1e-9);
        }
        const auto product = matrix.multiply(result.solution);
        const double true_residual = std::hypot(rhs[0]-product[0], rhs[1]-product[1]);
        TOXAL_REQUIRE(result.residual_norm <= 1.00001 * true_residual + 1e-220);
        TOXAL_REQUIRE(true_residual <= options.relative_tolerance *
            result.initial_residual_norm);
    }
}

TOXAL_TEST(conjugate_gradient_supports_tiny_matrix_with_scaled_preconditioner) {
    using namespace toxal::linalg;
    const double scale = 1e-200;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {
        {0,0,4*scale}, {0,1,scale}, {1,0,scale}, {1,1,3*scale}});
    const std::array expected{1.0, 2.0};
    const auto rhs = matrix.multiply(expected);
    SolverOptions options;
    options.preconditioner = PreconditionerType::Jacobi;
    options.absolute_tolerance = 0.0;
    options.relative_tolerance = 1e-11;
    const auto result = solve_conjugate_gradient(matrix, rhs, options);
    TOXAL_REQUIRE(result.converged && result.iterations > 0);
    for (std::size_t i = 0; i < 2; ++i) {
        TOXAL_REQUIRE_NEAR(result.solution[i], expected[i], 1e-9);
    }
    TOXAL_REQUIRE(result.residual_norm <= options.relative_tolerance *
        result.initial_residual_norm);
}

TOXAL_TEST(conjugate_gradient_norm_does_not_overflow_on_large_finite_rhs) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(2, 2, {{0,0,1.0}, {1,1,1.0}});
    const std::array expected{1e200, -1e200};
    SolverOptions options;
    options.relative_tolerance = 1e-12;
    options.absolute_tolerance = 0.0;
    const auto result = solve_conjugate_gradient(matrix, expected, options);
    TOXAL_REQUIRE(result.converged && result.iterations == 1);
    TOXAL_REQUIRE(std::isfinite(result.initial_residual_norm));
    TOXAL_REQUIRE(std::abs(result.initial_residual_norm / 1e200 - std::sqrt(2.0)) < 1e-13);
    TOXAL_REQUIRE(result.solution == std::vector<double>(expected.begin(), expected.end()));
}

TOXAL_TEST(conjugate_gradient_reports_accurate_norm_for_subnormal_squared_residual) {
    using namespace toxal::linalg;
    const auto identity = CsrMatrix::from_triplets(2, 2, {{0,0,1.0}, {1,1,1.0}});
    const std::array rhs{2e-162, 2e-162};
    SolverOptions options;
    options.absolute_tolerance = 0.0;
    const auto result = solve_conjugate_gradient(identity, rhs, options);
    TOXAL_REQUIRE(result.converged && result.iterations == 1);
    TOXAL_REQUIRE_NEAR(result.initial_residual_norm / std::hypot(rhs[0], rhs[1]), 1.0, 1e-14);
}

TOXAL_TEST(conjugate_gradient_jacobi_accepts_subnormal_positive_diagonal) {
    using namespace toxal::linalg;
    // The reciprocal of this finite diagonal overflows, but r/d is exactly 2.
    const double diagonal = 1e-310;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0, 0, diagonal}});
    const std::array rhs{2.0 * diagonal};
    SolverOptions options;
    options.preconditioner = PreconditionerType::Jacobi;
    options.absolute_tolerance = 0.0;
    options.relative_tolerance = 1e-10;
    const auto result = solve_conjugate_gradient(matrix, rhs, options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.iterations == 1);
    TOXAL_REQUIRE_NEAR(result.solution[0], 2.0, 1e-12);
    const auto product = matrix.multiply(result.solution);
    TOXAL_REQUIRE(product[0] == rhs[0]);
    TOXAL_REQUIRE(result.residual_norm == 0.0);
}

TOXAL_TEST(shared_matrix_cg_reuses_exact_values_and_releases_superseded_owner) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(2,2,{{0,0,4.0},{0,1,1.0},{1,0,1.0},{1,1,3.0}});
    auto first=std::make_shared<const CsrMatrix>(a);
    const auto equal=std::make_shared<const CsrMatrix>(a);
    const auto different=std::make_shared<const CsrMatrix>(CsrMatrix::from_triplets(2,2,{
        {0,0,4.0},{0,1,1.0},{1,0,1.0},{1,1,std::nextafter(3.0,4.0)}
    }));
    const auto non_spd=std::make_shared<const CsrMatrix>(
        CsrMatrix::from_triplets(2,2,{{0,0,1.0},{1,1,-1.0}}));
    const std::vector<double> rhs{1.0,2.0};
    SolverOptions options{100,1e-13,1e-14,PreconditionerType::IncompleteCholesky0};
    detail::SharedMatrixCgCache solver;
    const auto start=solver.solve(first,rhs,options);
    TOXAL_REQUIRE(start.converged && solver.factor_builds()==1);
    auto first_life=std::weak_ptr<const CsrMatrix>(first);
    first.reset();
    TOXAL_REQUIRE(!first_life.expired());

    const auto same=solver.solve(equal,rhs,options);
    TOXAL_REQUIRE(same.solution==start.solution && same.residual_norm==start.residual_norm);
    TOXAL_REQUIRE(same.iterations==start.iterations && solver.factor_builds()==1);
    TOXAL_REQUIRE(first_life.expired());

    bool invalid=false;
    try { (void)solver.solve(non_spd,rhs,options); }
    catch (const std::invalid_argument&) { invalid=true; }
    TOXAL_REQUIRE(invalid && solver.factor_builds()==1);
    TOXAL_REQUIRE(solver.solve(equal,rhs,options).solution==same.solution);
    TOXAL_REQUIRE(solver.factor_builds()==1);

    const auto changed=solver.solve(different,rhs,options);
    TOXAL_REQUIRE(changed.converged && solver.factor_builds()==2);
    const auto applied=different->multiply(changed.solution);
    TOXAL_REQUIRE_NEAR(applied[0],rhs[0],1e-13);
    TOXAL_REQUIRE_NEAR(applied[1],rhs[1],1e-13);

    options.preconditioner=PreconditionerType::Jacobi;
    const auto plain=solve_conjugate_gradient(a,rhs,options);
    const auto shared=solver.solve(equal,rhs,options);
    TOXAL_REQUIRE(shared.solution==plain.solution && solver.factor_builds()==2);
    invalid=false;
    try { (void)solver.solve({},rhs,options); }
    catch (const std::invalid_argument&) { invalid=true; }
    TOXAL_REQUIRE(invalid && solver.factor_builds()==2);
}

TOXAL_TEST(conjugate_gradient_workspace_preserves_inputs_and_iteration_limit_across_modes) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(4,4,{
        {0,0,4},{0,1,-1},{1,0,-1},{1,1,5},{1,2,-2},
        {2,1,-2},{2,2,7},{2,3,1},{3,2,1},{3,3,6}
    });
    const std::vector<double> exact{1.0,0.0,2.0,-3.0};
    const std::vector<double> rhs{4.0,-5.0,11.0,-16.0};
    const std::vector<double> guess{0.25,0.25,0.25,0.25};
    for (auto type : {PreconditionerType::None,PreconditionerType::Jacobi,
                      PreconditionerType::IncompleteCholesky0}) {
        CachedConjugateGradient cached;
        const SolverOptions options{20,1e-12,1e-14,type};
        const auto solved=cached.solve(a,rhs,options,guess);
        TOXAL_REQUIRE(solved.converged);
        for (std::size_t i=0;i<exact.size();++i) {
            TOXAL_REQUIRE_NEAR(solved.solution[i],exact[i],1e-11);
        }
        auto limited=options;
        if (type != PreconditionerType::IncompleteCholesky0) {
            limited.max_iterations=1;
            const auto result=cached.solve(a,rhs,limited,guess);
            TOXAL_REQUIRE(!result.converged && result.iterations==1);
            TOXAL_REQUIRE(result.message=="Maximum iteration count reached before convergence.");
        }
        const auto already=cached.solve(a,rhs,options,exact);
        TOXAL_REQUIRE(already.converged && already.iterations==0 && already.solution==exact);
        const auto again=cached.solve(a,rhs,options,guess);
        TOXAL_REQUIRE(again.solution==solved.solution && again.iterations==solved.iterations);
        TOXAL_REQUIRE(rhs==std::vector<double>({4.0,-5.0,11.0,-16.0}));
        TOXAL_REQUIRE(guess==std::vector<double>(4,0.25));
    }
}

TOXAL_TEST(conjugate_gradient_workspace_checks_true_residual_when_recurrence_rounds_to_zero) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(1,1,{{0,0,3.0}});
    const std::array rhs{0x1.6a7a5616a7a56p-5};
    // On the binary64 non-contracted path, the first recursive residual is
    // zero but b-3*x is -2^-57, so it must use the replacement residual.
    const SolverOptions once{1,0.0,1e-20,PreconditionerType::None};
    const auto first=solve_conjugate_gradient(a,rhs,once);
    const auto residual=[&](const auto& result) {
        return std::abs(rhs[0]-a.multiply(result.solution)[0]);
    };
    const auto first_true=residual(first);
    TOXAL_REQUIRE(!first.converged || first_true<=once.absolute_tolerance);
    if (first_true>once.absolute_tolerance) TOXAL_REQUIRE(!first.converged);
    auto retry=once;
    retry.max_iterations=20;
    const auto final=solve_conjugate_gradient(a,rhs,retry);
    TOXAL_REQUIRE(final.converged && residual(final)<=retry.absolute_tolerance);
    TOXAL_REQUIRE(final.residual_norm==residual(final));
}

TOXAL_TEST(conjugate_gradient_exhaustion_reports_the_returned_solutions_true_residual) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(2,2,{{0,0,4.25},{0,1,.75},{1,0,.75},{1,1,5.5}});
    const std::array rhs{1.0,2.0};
    const SolverOptions cap{1,0.0,1e-16,PreconditionerType::None};
    const auto r=solve_conjugate_gradient(a,rhs,cap);
    TOXAL_REQUIRE(!r.converged && r.iterations==1);
    TOXAL_REQUIRE(r.message=="Maximum iteration count reached before convergence.");
    const auto ax=a.multiply(r.solution);
    const double a0=rhs[0]-ax[0], a1=rhs[1]-ax[1];
    TOXAL_REQUIRE(r.residual_norm==std::sqrt(a0*a0+a1*a1));
}

TOXAL_TEST(shared_cg_kernel_timings_count_setup_products_and_preconditioning_without_changing_solution) {
    using namespace toxal::linalg;
    const auto a=std::make_shared<const CsrMatrix>(CsrMatrix::from_triplets(
        2,2,{{0,0,4.25},{0,1,.75},{1,0,.75},{1,1,5.5}}));
    const std::array rhs{1.0,2.0};
    for (const auto type:{PreconditionerType::None,PreconditionerType::Jacobi,
                          PreconditionerType::IncompleteCholesky0}) {
        const SolverOptions opts{20,1e-12,1e-14,type};
        const auto normal=solve_conjugate_gradient(*a,rhs,opts);
        TOXAL_REQUIRE(normal.converged);
        detail::SharedMatrixCgCache cache;
        ConjugateGradientTimings measured;
        for (const bool cold:{true,false}) {
            const auto r=cache.solve(a,rhs,opts,{},&measured);
            TOXAL_REQUIRE(r.converged && r.solution==normal.solution && r.iterations==normal.iterations);
            TOXAL_REQUIRE(r.residual_norm==normal.residual_norm);
            TOXAL_REQUIRE(measured.factor_builds==(cold && type==PreconditionerType::IncompleteCholesky0 ? 1U:0U));
            TOXAL_REQUIRE(measured.matvec_calls>=r.iterations+2U);
            TOXAL_REQUIRE(measured.preconditioner_calls==(type==PreconditionerType::None ? 0U:r.iterations));
            for (const double t:{measured.setup_seconds,measured.matvec_seconds,measured.preconditioner_seconds})
                TOXAL_REQUIRE(std::isfinite(t) && t>=0.);
        }
        const auto at_solution=cache.solve(a,rhs,opts,normal.solution,&measured);
        TOXAL_REQUIRE(at_solution.converged && at_solution.iterations==0);
        TOXAL_REQUIRE(measured.factor_builds==0 && measured.matvec_calls==1 && measured.preconditioner_calls==0);
    }
}

TOXAL_TEST(conjugate_gradient_breakdown_reports_the_returned_iterate_residual) {
    using namespace toxal::linalg;
    // An indefinite second direction fails after the first correction rounds
    // at the large first component. The recursive residual is then stale.
    const auto matrix = CsrMatrix::from_triplets(2, 2, {{0, 0, 1.0}, {1, 1, -0.25}});
    const std::array rhs{1.0e16 + 2.0, 1.0};
    const std::array initial{1.0e16, 0.0};
    const auto result = solve_conjugate_gradient(matrix, rhs, {}, initial);
    TOXAL_REQUIRE(!result.converged && result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("search-direction curvature") != std::string::npos);
    const auto product = matrix.multiply(result.solution);
    const double expected = std::hypot(rhs[0] - product[0], rhs[1] - product[1]);
    TOXAL_REQUIRE_NEAR(expected, 4.0 / 3.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(result.residual_norm, expected, 1.0e-14);
}

TOXAL_TEST(conjugate_gradient_reports_infinite_residual_for_a_nonfinite_iterate) {
    using namespace toxal::linalg;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0, 0, 1.0e-308}});
    const std::array rhs{2.0};
    const auto result = solve_conjugate_gradient(matrix, rhs);
    TOXAL_REQUIRE(!result.converged && result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("solution or residual") != std::string::npos);
    TOXAL_REQUIRE(std::isinf(result.residual_norm) && result.residual_norm > 0.0);
}

TOXAL_TEST(conjugate_gradient_unpreconditioned_common_scale_preserves_solution) {
    using namespace toxal::linalg;
    const std::array scales{1e-300,1e-200,1e200,1e300};
    const std::array expected{1.0,2.0};
    for (const double scale : scales) {
        const auto matrix=CsrMatrix::from_triplets(2,2,{
            {0,0,4*scale},{0,1,scale},{1,0,scale},{1,1,3*scale}});
        const auto rhs=matrix.multiply(expected);
        SolverOptions options{50,1e-12,0.0,PreconditionerType::None};
        const auto result=solve_conjugate_gradient(matrix,rhs,options);
        TOXAL_REQUIRE(result.converged && result.iterations>0);
        TOXAL_REQUIRE_NEAR(result.solution[0],expected[0],1e-10);
        TOXAL_REQUIRE_NEAR(result.solution[1],expected[1],1e-10);
        const auto product=matrix.multiply(result.solution);
        const double residual=std::hypot(rhs[0]-product[0],rhs[1]-product[1]);
        TOXAL_REQUIRE(std::abs(result.residual_norm-residual)<=1e-14*residual);
        TOXAL_REQUIRE(residual<=options.relative_tolerance*result.initial_residual_norm);
    }
}

TOXAL_TEST(conjugate_gradient_scaled_unpreconditioned_subnormal_matrix) {
    using namespace toxal::linalg;
    const double diagonal=1e-310;
    const auto matrix=CsrMatrix::from_triplets(1,1,{{0,0,diagonal}});
    const std::array rhs{2.0*diagonal};
    SolverOptions options{20,1e-10,0.0,PreconditionerType::None};
    const auto result=solve_conjugate_gradient(matrix,rhs,options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0],2.0,1e-9);
    const double physical_residual=std::abs(rhs[0]-matrix.multiply(result.solution)[0]);
    TOXAL_REQUIRE(result.residual_norm==physical_residual);
    TOXAL_REQUIRE(physical_residual<=options.relative_tolerance*result.initial_residual_norm);
}

TOXAL_TEST(conjugate_gradient_scaled_warm_start_and_iteration_limit_audit) {
    using namespace toxal::linalg;
    const double scale=1e200;
    const auto matrix=CsrMatrix::from_triplets(2,2,{
        {0,0,4*scale},{0,1,scale},{1,0,scale},{1,1,3*scale}});
    const std::array exact{1.0,2.0};
    const std::array guess{0.25,1.25};
    const auto rhs=matrix.multiply(exact);
    SolverOptions options{1,1e-13,0.0,PreconditionerType::None};
    const auto limited=solve_conjugate_gradient(matrix,rhs,options,guess);
    TOXAL_REQUIRE(!limited.converged && limited.iterations==1);
    const auto prod=matrix.multiply(limited.solution);
    TOXAL_REQUIRE(limited.residual_norm==std::hypot(rhs[0]-prod[0],rhs[1]-prod[1]));
    options.max_iterations=50;
    const auto result=solve_conjugate_gradient(matrix,rhs,options,guess);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE_NEAR(result.solution[0],exact[0],1e-11);
    TOXAL_REQUIRE_NEAR(result.solution[1],exact[1],1e-11);
}

TOXAL_TEST(conjugate_gradient_scaled_negative_curvature_still_fails) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(1,1,{{0,0,-1e200}});
    const std::array rhs{1e200};
    SolverOptions options{20,1e-12,0.0,PreconditionerType::None};
    const auto result=solve_conjugate_gradient(a,rhs,options);
    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.message.find("curvature")!=std::string::npos);
}
