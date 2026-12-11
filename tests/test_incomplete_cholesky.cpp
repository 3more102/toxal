#include "test_framework.hpp"

#include "toxal/fem/transient_heat_3d.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/linalg/bicgstab.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include "toxal/linalg/gmres.hpp"
#include "toxal/linalg/incomplete_cholesky.hpp"
#include "../src/linalg/compact_ic0_factor.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace toxal::linalg;

template<class F>
bool rejects(F&& action) {
    try {
        action();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

SolverOptions ic_options() {
    SolverOptions options;
    options.preconditioner = PreconditionerType::IncompleteCholesky0;
    options.relative_tolerance = 1e-12;
    return options;
}
} // namespace

TOXAL_TEST(ic0_gives_the_known_incomplete_inverse_on_a_four_cycle) {
    const auto matrix = CsrMatrix::from_triplets(4, 4, {
        {0,0,4}, {1,1,4}, {2,2,4}, {3,3,4}, {0,1,-1}, {1,0,-1},
        {1,2,-1}, {2,1,-1}, {2,3,-1}, {3,2,-1}, {0,3,-1}, {3,0,-1}});
    const IncompleteCholesky0 factor(matrix);
    TOXAL_REQUIRE(factor.dimension() == 4 && factor.stored_entries() == 8);
    // LL^T matches A on its original pattern. L10 = L30 = -1/2,
    // giving (LL^T)13 = (LL^T)31 = 1/4, whereas A13 = A31 = 0.
    for (const auto& exact : std::array{std::array{1.,2.,-3.,4.}, std::array{0.,-4.,2.,1.}}) {
        auto rhs = matrix.multiply(exact);
        rhs[1] += exact[3]/4;
        rhs[3] += exact[1]/4;
        const auto result = factor.apply(rhs);
        for (std::size_t i = 0; i < 4; ++i) TOXAL_REQUIRE_NEAR(result[i], exact[i], 3e-15);
    }
}

TOXAL_TEST(ic0_solves_a_full_spd_pattern_in_one_cg_iteration_and_reports_true_residual) {
    // A = L L^T for an integer lower triangular L with nonzero row intersections.
    const auto matrix = CsrMatrix::from_triplets(4, 4, {
        {0,0,4}, {0,1,2}, {0,2,-2}, {0,3,4}, {1,0,2}, {1,1,5}, {1,2,1}, {1,3,4},
        {2,0,-2}, {2,1,1}, {2,2,11}, {2,3,2}, {3,0,4}, {3,1,4}, {3,2,2}, {3,3,10}});
    const std::array exact{1.,-2.,3.,0.25};
    const auto rhs = matrix.multiply(exact);
    const auto result = solve_conjugate_gradient(matrix, rhs, ic_options(), std::array{0.,1.,0.,0.});
    TOXAL_REQUIRE(result.converged && result.iterations == 1);
    TOXAL_REQUIRE(result.message.find("IC(0)") != std::string::npos);
    const auto product = matrix.multiply(result.solution);
    double true_norm = 0;
    for (std::size_t i = 0; i < exact.size(); ++i) {
        TOXAL_REQUIRE_NEAR(result.solution[i], exact[i], 4e-14);
        true_norm = std::hypot(true_norm, rhs[i]-product[i]);
    }
    TOXAL_REQUIRE_NEAR(result.residual_norm, true_norm, 1e-26);
}

TOXAL_TEST(ic0_accepts_well_conditioned_correlations_across_material_units) {
    for (double s : {1e-240, 1.0, 1e240}) {
        const auto matrix = CsrMatrix::from_triplets(2,2,{{0,0,4*s},{0,1,s},{1,0,s},{1,1,3*s}});
        const auto result = IncompleteCholesky0(matrix).apply(std::array{2*s,-5*s});
        TOXAL_REQUIRE_NEAR(result[0], 1, 2e-15);
        TOXAL_REQUIRE_NEAR(result[1], -2, 2e-15);
    }
    const auto diagonal = CsrMatrix::from_triplets(2,2,{{0,0,1e-240},{1,1,1e240}});
    const auto scaled = IncompleteCholesky0(diagonal).apply(std::array{1e-240,-2e240});
    TOXAL_REQUIRE_NEAR(scaled[0], 1, 2e-15);
    TOXAL_REQUIRE_NEAR(scaled[1], -2, 2e-15);
}

TOXAL_TEST(ic0_rejects_asymmetry_unresolved_pivots_and_invalid_applications) {
    TOXAL_REQUIRE(rejects([] { (void)IncompleteCholesky0(CsrMatrix::from_triplets(2,3,{})); }));
    TOXAL_REQUIRE(rejects([] { (void)IncompleteCholesky0(CsrMatrix::from_triplets(2,2,{{0,0,1}})); }));
    for (const auto& entries : std::vector<std::vector<Triplet>>{
             {{0,0,2},{1,1,2},{0,1,0.5}}, {{0,0,2},{1,1,2},{1,0,0.5}},
             {{0,0,2},{1,1,2},{0,1,0.5},{1,0,0.6}},
             {{0,0,2},{1,1,2},{0,1,2},{1,0,2}}}) {
        TOXAL_REQUIRE(rejects([&] { (void)IncompleteCholesky0(CsrMatrix::from_triplets(2,2,entries)); }));
    }
    const auto identity = CsrMatrix::from_triplets(1,1,{{0,0,1}});
    const IncompleteCholesky0 factor(identity);
    TOXAL_REQUIRE(rejects([&] { (void)factor.apply({}); }));
    TOXAL_REQUIRE(rejects([&] { (void)factor.apply(std::array{std::numeric_limits<double>::infinity()}); }));
    GmresOptions gmres;
    gmres.solver = ic_options();
    TOXAL_REQUIRE(rejects([&] { (void)solve_gmres(identity, std::array{1.}, gmres); }));
    TOXAL_REQUIRE(rejects([&] { (void)solve_bicgstab(identity, std::array{1.}, ic_options()); }));
}

TOXAL_TEST(ic0_reports_breakdown_on_an_spd_matrix_whose_zero_fill_pivot_is_negative) {
    // Leading principal minors 4, 27, 99 and 54 are positive. Omission of
    // the fill at (3,1) nevertheless gives a negative final IC(0) pivot.
    const auto matrix = CsrMatrix::from_triplets(4,4,{
        {0,0,4}, {1,1,9}, {2,2,9}, {3,3,9}, {0,1,3}, {1,0,3},
        {1,2,-6}, {2,1,-6}, {2,3,-4}, {3,2,-4}, {0,3,-5}, {3,0,-5}});
    TOXAL_REQUIRE(rejects([&] { (void)solve_conjugate_gradient(matrix, std::array{1.,1.,1.,1.}, ic_options()); }));
}

TOXAL_TEST(ic0_accelerates_a_tetrahedral_diffusion_solution_at_the_same_tolerance) {
    using namespace toxal::fem;
    auto box = make_box_mesh_3d(0,1,0,1,0,1, 6,6,6);
    ScalarDiffusion3DProblem p;
    p.mesh = box.mesh;
    p.diffusivity_tensor = [](double,double,double) { return SymmetricTensor3D{2,3,4,0.25,-0.2,0.15}; };
    p.source = [](double,double,double) { return 0.0; };
    const auto exact = [](double x,double y,double z) { return 1+x-2*y+z; };
    for (const auto& face : box.boundary_faces) p.dirichlet_faces.push_back({face, exact});
    auto options = ic_options();
    const auto ic = solve_scalar_diffusion_3d(p, options);
    options.preconditioner = PreconditionerType::Jacobi;
    const auto jacobi = solve_scalar_diffusion_3d(p, options);
    TOXAL_REQUIRE(ic.linear_solver.converged && jacobi.linear_solver.converged);
    TOXAL_REQUIRE(ic.linear_solver.iterations < jacobi.linear_solver.iterations);
    TOXAL_REQUIRE(ic.linear_solver.residual_norm <= options.relative_tolerance * ic.linear_solver.initial_residual_norm);
    for (std::size_t i = 0; i < p.mesh.nodes.size(); ++i) {
        const auto& n = p.mesh.nodes[i];
        TOXAL_REQUIRE_NEAR(ic.values[i], exact(n.x,n.y,n.z), 1e-10);
        TOXAL_REQUIRE_NEAR(ic.values[i], jacobi.values[i], 1e-10);
    }
}

TOXAL_TEST(ic0_and_jacobi_agree_on_fixed_step_transient_heat_histories) {
    using namespace toxal::fem;
    const auto box = make_box_mesh_3d(0,1,0,1,0,1, 3,3,3);

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        TransientHeat3DProblem p;
        p.diffusion.mesh = box.mesh;
        p.diffusion.diffusivity_tensor = [](double x,double,double) {
            return SymmetricTensor3D{2+x,3,1,0.3,0.1,-0.2};
        };
        p.volumetric_capacity = [](double,double,double) { return 1.0; };
        p.diffusion.source = [](double,double,double) { return 0.0; };
        p.initial_temperature.resize(p.diffusion.mesh.nodes.size());
        for (std::size_t i = 0; i < p.diffusion.mesh.nodes.size(); ++i) {
            const auto& node = p.diffusion.mesh.nodes[i];
            p.initial_temperature[i] =
                64*node.x*(1-node.x)*node.y*(1-node.y)*node.z*(1-node.z);
        }
        for (const auto& face : box.boundary_faces) {
            p.diffusion.dirichlet_faces.push_back({face,
                [](double,double,double) { return 0.0; }});
        }

        TransientHeat3DOptions options;
        options.scheme = scheme;
        options.start_time = 0.5;
        options.time_step = 0.025;
        options.steps = 4;
        options.solver_options = ic_options();
        const auto ic = solve_transient_heat_3d(p, options);
        options.solver_options.preconditioner = PreconditionerType::Jacobi;
        const auto jacobi = solve_transient_heat_3d(p, options);

        TOXAL_REQUIRE(ic.linear_solvers.size() == options.steps);
        TOXAL_REQUIRE(ic.diagnostics.size() == options.steps);
        TOXAL_REQUIRE(ic.final_time == jacobi.final_time);
        TOXAL_REQUIRE_NEAR(ic.final_time, 0.6, 1e-12);
        for (std::size_t i = 0; i < ic.temperature.size(); ++i) {
            TOXAL_REQUIRE_NEAR(ic.temperature[i], jacobi.temperature[i], 2e-10);
        }
        for (std::size_t step = 0; step < options.steps; ++step) {
            const auto& ic_solve = ic.linear_solvers[step];
            TOXAL_REQUIRE(ic_solve.converged);
            TOXAL_REQUIRE(ic_solve.message.find("IC(0)") != std::string::npos);
            TOXAL_REQUIRE(jacobi.linear_solvers[step].converged);
            TOXAL_REQUIRE_NEAR(ic.diagnostics[step].time,
                              jacobi.diagnostics[step].time, 1e-12);
            TOXAL_REQUIRE_NEAR(ic.diagnostics[step].heat_content,
                              jacobi.diagnostics[step].heat_content, 2e-9);
            TOXAL_REQUIRE_NEAR(ic.diagnostics[step].balance_residual, 0.0, 2e-10);
            TOXAL_REQUIRE_NEAR(jacobi.diagnostics[step].balance_residual, 0.0, 2e-10);
        }
    }
}


TOXAL_TEST(cached_cg_reuses_identical_matrices_and_rebuilds_changed_coefficients_or_patterns) {
    const auto matrix = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {1,1,5}, {2,2,6},
        {0,1,-1}, {1,0,-1}, {1,2,-1}, {2,1,-1}});
    const auto changed_coefficients = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {1,1,5.5}, {2,2,6},
        {0,1,-1}, {1,0,-1}, {1,2,-1}, {2,1,-1}});
    // Same dimensions and nnz as matrix, but a different sparsity pattern.
    const auto changed_pattern = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {1,1,5}, {2,2,6},
        {0,2,-1}, {2,0,-1}, {1,2,-1}, {2,1,-1}});
    const std::array solution_one{1.0, -2.0, 3.0};
    const std::array solution_two{-4.0, 3.0, 1.0};
    const auto options = ic_options();
    CachedConjugateGradient cache;

    const auto first = cache.solve(matrix, matrix.multiply(solution_one), options);
    TOXAL_REQUIRE(first.converged && cache.factor_builds() == 1);
    const auto second = cache.solve(matrix, matrix.multiply(solution_two), options);
    TOXAL_REQUIRE(second.converged && cache.factor_builds() == 1);
    const auto reordered_matrix = CsrMatrix::from_triplets(3, 3, {
        {2,1,-1}, {1,2,-1}, {1,0,-1}, {0,1,-1},
        {2,2,6}, {1,1,5}, {0,0,4}
    });
    const auto reordered = cache.solve(
        reordered_matrix, reordered_matrix.multiply(solution_two), options);
    TOXAL_REQUIRE(reordered.converged && cache.factor_builds() == 1);
    for (std::size_t i = 0; i < 3; ++i) {
        TOXAL_REQUIRE_NEAR(first.solution[i], solution_one[i], 1e-11);
        TOXAL_REQUIRE_NEAR(second.solution[i], solution_two[i], 1e-11);
    }

    const auto third = cache.solve(
        changed_coefficients, changed_coefficients.multiply(solution_one), options);
    TOXAL_REQUIRE(third.converged && cache.factor_builds() == 2);
    const auto fourth = cache.solve(
        changed_pattern, changed_pattern.multiply(solution_two), options);
    TOXAL_REQUIRE(fourth.converged && cache.factor_builds() == 3);
    for (std::size_t i = 0; i < 3; ++i) {
        TOXAL_REQUIRE_NEAR(third.solution[i], solution_one[i], 1e-11);
        TOXAL_REQUIRE_NEAR(fourth.solution[i], solution_two[i], 1e-11);
    }

    // A different preconditioner bypasses the IC(0) cache without invalidating it.
    auto jacobi = options;
    jacobi.preconditioner = PreconditionerType::Jacobi;
    TOXAL_REQUIRE(cache.solve(changed_pattern, changed_pattern.multiply(solution_one), jacobi).converged);
    TOXAL_REQUIRE(cache.factor_builds() == 3);
    TOXAL_REQUIRE(cache.solve(changed_pattern, changed_pattern.multiply(solution_one), options).converged);
    TOXAL_REQUIRE(cache.factor_builds() == 3);

    // A failed rebuild must leave the last valid matrix/factor pair usable.
    const auto bad_spd = CsrMatrix::from_triplets(4,4,{
        {0,0,4}, {1,1,9}, {2,2,9}, {3,3,9}, {0,1,3}, {1,0,3},
        {1,2,-6}, {2,1,-6}, {2,3,-4}, {3,2,-4}, {0,3,-5}, {3,0,-5}});
    TOXAL_REQUIRE(rejects([&] {
        (void)cache.solve(bad_spd, std::array{1.0,1.0,1.0,1.0}, options);
    }));
    TOXAL_REQUIRE(cache.factor_builds() == 3);
    TOXAL_REQUIRE(cache.solve(changed_pattern, changed_pattern.multiply(solution_two), options).converged);
    TOXAL_REQUIRE(cache.factor_builds() == 3);
}

TOXAL_TEST(compact_ic0_indices_check_both_dimensions_and_offsets_without_narrowing) {
    using toxal::linalg::detail::ic0_u32_fits;
    constexpr std::uint64_t max32=std::numeric_limits<std::uint32_t>::max();
    TOXAL_REQUIRE(ic0_u32_fits(max32+1U,max32));
    TOXAL_REQUIRE(!ic0_u32_fits(max32+2U,max32));
    TOXAL_REQUIRE(!ic0_u32_fits(max32+1U,max32+1U));
    TOXAL_REQUIRE(!ic0_u32_fits(0,0));
}

TOXAL_TEST(compact_ic0_matches_native_apply_on_sparse_rows_and_rejects_bad_input) {
    using namespace toxal::linalg;
    constexpr std::size_t n=160;
    std::vector<Triplet> entries;
    for (std::size_t i=0;i<n;++i) {
        entries.push_back({i,i,10.0+static_cast<double>(i%7)});
        for (const auto offset : {1U,5U,19U}) {
            if (i+offset<n) {
                const auto v=(i%2==0 ? .125 : -.125)*offset;
                entries.push_back({i,i+offset,v});
                entries.push_back({i+offset,i,v});
            }
        }
    }
    const auto a=CsrMatrix::from_triplets(n,n,entries);
    const IncompleteCholesky0 native(a);
    const detail::CompactIc0Factor compact(a);
    TOXAL_REQUIRE(compact.uses_u32()==(sizeof(std::size_t)>sizeof(std::uint32_t)));
    std::vector<double> rhs(n), out(n);
    for (std::size_t trial=0;trial<17;++trial) {
        for (std::size_t i=0;i<n;++i) {
            rhs[i]=.125*(static_cast<double>((trial*19+i*13)%105)-52.0);
        }
        compact.apply_into(rhs,out);
        TOXAL_REQUIRE(out==native.apply(rhs));
    }
    // CG uses separate scratch; exact aliasing also occurs in one-vector solves.
    auto in_place=rhs;
    compact.apply_into(in_place,in_place);
    for (std::size_t i=0;i<n;++i) {
        TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(in_place[i])==std::bit_cast<std::uint64_t>(out[i]));
    }
    const auto previous_output=out;
    bool bad_width=false, nonfinite=false;
    try { compact.apply_into(rhs,std::span(out).first(n-1)); }
    catch (const std::invalid_argument&) { bad_width=true; }
    rhs.back()=std::numeric_limits<double>::infinity();
    try { compact.apply_into(rhs,out); }
    catch (const std::invalid_argument&) { nonfinite=true; }
    TOXAL_REQUIRE(bad_width && nonfinite);
    TOXAL_REQUIRE(out==previous_output);
}

TOXAL_TEST(ic0_fma_dispatch_can_force_portable_and_keeps_both_index_widths_exact) {
    using namespace toxal::linalg::detail;
    const auto portable=choose_ic0_apply_kernels(false);
    const auto automatic=choose_ic0_apply_kernels();
    TOXAL_REQUIRE(!portable.uses_x86_fma);
    TOXAL_REQUIRE((automatic.compact!=portable.compact)==automatic.uses_x86_fma);
    TOXAL_REQUIRE((automatic.native!=portable.native)==automatic.uses_x86_fma);
    const auto check=[&](auto compact_tag, auto selected, auto fallback) {
        using Index=decltype(compact_tag);
        const std::vector<Index> offsets{0,0,1,3,4}, cols{0,0,1,2};
        const std::vector<double> lower{0.17,-0.12,0.013,0.375};
        const std::vector<double> diagonal{1.3,0.875,2.0,1.4};
        for (int trial=0;trial<100;++trial) {
            std::vector<double> a{std::ldexp(1.1,trial-55),-.125*trial,
                                  trial%2==0 ? -0. : 0., -.49613};
            const auto rhs=a;
            auto b=a;
            selected(offsets,cols,lower,diagonal,rhs,a);
            fallback(offsets,cols,lower,diagonal,b,b);
            for (std::size_t i=0;i<a.size();++i) {
                TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(a[i])==std::bit_cast<std::uint64_t>(b[i]));
            }
        }

        const std::vector<Index> single_offsets{0,0};
        std::string current, baseline;
        auto overflow=[&](auto f, auto& error) {
            std::array values{std::numeric_limits<double>::max()};
            try { f(single_offsets,{},{},{0.5},values,values); }
            catch (const std::overflow_error& e) { error=e.what(); }
        };
        overflow(selected,current);
        overflow(fallback,baseline);
        TOXAL_REQUIRE(!current.empty() && current==baseline);
    };
    check(std::uint32_t{},automatic.compact,portable.compact);
    check(std::size_t{},automatic.native,portable.native);
}

TOXAL_TEST(compact_ic0_automatic_and_forced_portable_keep_factor_solve_identical) {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(3,3,{
        {0,0,4.25},{0,1,.32},{1,0,.32},{1,1,5.5},{1,2,-.19},{2,1,-.19},{2,2,1.4}});
    const detail::CompactIc0Factor automatic(a);
    const detail::CompactIc0Factor portable(a,false);
    TOXAL_REQUIRE(!portable.uses_x86_fma());
    const std::array rhs{-.125,0.75,-.32};
    std::array<double,3> x{}, y{};
    automatic.apply_into(rhs,x);
    portable.apply_into(rhs,y);
    TOXAL_REQUIRE(x==y);
    const IncompleteCholesky0 native(a);
    for (std::size_t i=0;i<x.size();++i) {
        TOXAL_REQUIRE(x[i]==native.apply(rhs)[i]);
    }
}
