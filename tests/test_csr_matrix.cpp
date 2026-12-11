#include "test_framework.hpp"

#include "toxal/linalg/csr_matrix.hpp"
#include "../src/linalg/streaming_csr_builder.hpp"
#include "../src/linalg/ordered_csr_builder.hpp"
#include "../src/linalg/streaming_csr_combination.hpp"
#include "../src/linalg/csr_dirichlet_projection.hpp"
#include "../src/linalg/csr_row_dot.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"

#include <cmath>
#include <bit>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

TOXAL_TEST(csr_matrix_combines_duplicate_entries) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 2.0},
        {0, 0, 3.0},
        {0, 1, -1.0},
        {1, 0, 4.0},
        {1, 1, 0.0}
    };

    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);

    TOXAL_REQUIRE(matrix.rows() == 2);
    TOXAL_REQUIRE(matrix.columns() == 2);
    TOXAL_REQUIRE(matrix.non_zeros() == 3);
    TOXAL_REQUIRE_NEAR(matrix.at(0, 0), 5.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(matrix.at(0, 1), -1.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(matrix.at(1, 0), 4.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(matrix.at(1, 1), 0.0, 1.0e-14);
}

TOXAL_TEST(csr_matrix_vector_product_is_correct) {
    const std::vector<toxal::linalg::Triplet> entries{
        {0, 0, 4.0}, {0, 1, 1.0},
        {1, 0, 1.0}, {1, 1, 3.0}
    };
    const auto matrix = toxal::linalg::CsrMatrix::from_triplets(2, 2, entries);
    const std::vector<double> vector{1.0, 2.0};
    const auto result = matrix.multiply(vector);

    TOXAL_REQUIRE_NEAR(result[0], 6.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(result[1], 7.0, 1.0e-14);
}

TOXAL_TEST(csr_matrix_rejects_out_of_range_triplet) {
    bool threw = false;
    try {
        const std::vector<toxal::linalg::Triplet> entries{{2, 0, 1.0}};
        static_cast<void>(toxal::linalg::CsrMatrix::from_triplets(2, 2, entries));
    } catch (const std::out_of_range&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}


TOXAL_TEST(csr_linear_combination_merges_sparse_entries) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    const auto a = CsrMatrix::from_triplets(3, 3, {
        {0, 0, 1.0}, {0, 2, 2.0}, {2, 2, 3.0}
    });
    const auto b = CsrMatrix::from_triplets(3, 3, {
        {0, 1, 4.0}, {0, 2, -1.0}, {1, 1, 5.0}
    });
    const auto c = CsrMatrix::linear_combination(a, 2.0, b, 3.0);
    TOXAL_REQUIRE_NEAR(c.at(0, 0), 2.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(c.at(0, 1), 12.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(c.at(0, 2), 1.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(c.at(1, 1), 15.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(c.at(2, 2), 6.0, 1.0e-14);
    std::size_t visited = 0;
    c.for_each_nonzero([&](std::size_t, std::size_t, double) {
        ++visited;
    });
    TOXAL_REQUIRE(visited == c.non_zeros());
}


TOXAL_TEST(csr_exact_equality_checks_dimensions_pattern_and_coefficients) {
    using toxal::linalg::CsrMatrix;
    const auto a = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {0,1,-1}, {1,0,-1}, {1,1,5}, {2,2,6}
    });
    const auto reorder = CsrMatrix::from_triplets(3, 3, {
        {2,2,6}, {1,1,5}, {1,0,-1}, {0,1,-1}, {0,0,4}
    });
    const auto changed_value = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {0,1,-1}, {1,0,-1}, {1,1,5.000000000000001}, {2,2,6}
    });
    const auto changed_pattern = CsrMatrix::from_triplets(3, 3, {
        {0,0,4}, {0,2,-1}, {1,0,-1}, {1,1,5}, {2,2,6}
    });
    const auto changed_dimensions = CsrMatrix::from_triplets(4, 4, {
        {0,0,4}, {0,1,-1}, {1,0,-1}, {1,1,5}, {2,2,6}
    });
    TOXAL_REQUIRE(a.exactly_equal(a));
    TOXAL_REQUIRE(a.exactly_equal(reorder));
    TOXAL_REQUIRE(reorder.exactly_equal(a));
    TOXAL_REQUIRE(!a.exactly_equal(changed_value));
    TOXAL_REQUIRE(!a.exactly_equal(changed_pattern));
    TOXAL_REQUIRE(!a.exactly_equal(changed_dimensions));
}


TOXAL_TEST(csr_matrix_vector_product_recovers_overflowing_products_that_cancel) {
    using toxal::linalg::CsrMatrix;
    const double coefficient = std::ldexp(1.0, 800);
    const double vector_scale = std::ldexp(1.0, 400);
    const auto matrix = CsrMatrix::from_triplets(1, 2, {
        {0, 0, coefficient}, {0, 1, -coefficient}
    });
    const auto result = matrix.multiply(std::vector<double>{vector_scale, vector_scale});
    TOXAL_REQUIRE(std::isfinite(result[0]));
    TOXAL_REQUIRE(result[0] == 0.0);
}

TOXAL_TEST(csr_matrix_vector_product_preserves_small_residual_after_overflow_cancellation) {
    using toxal::linalg::CsrMatrix;
    const double coefficient = std::ldexp(1.0, 800);
    const double vector_scale = std::ldexp(1.0, 400);
    const auto matrix = CsrMatrix::from_triplets(1, 3, {
        {0, 0, coefficient}, {0, 1, -coefficient}, {0, 2, 1.0}
    });
    const auto result = matrix.multiply(
        std::vector<double>{vector_scale, vector_scale, 1.0});
    TOXAL_REQUIRE(result[0] == 1.0);
}

TOXAL_TEST(csr_matrix_vector_product_recovers_small_term_after_exact_cancellation) {
    using toxal::linalg::CsrMatrix;
    const double large = std::ldexp(1.0, 500);
    const auto matrix = CsrMatrix::from_triplets(1, 3, {
        {0, 0, large}, {0, 1, 1.0}, {0, 2, -large}
    });
    const auto result = matrix.multiply(std::vector<double>{1.0, 1.0, 1.0});
    TOXAL_REQUIRE(result[0] == 1.0);
}

TOXAL_TEST(csr_matrix_vector_product_preserves_representable_subnormal_result) {
    using toxal::linalg::CsrMatrix;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {
        {0, 0, std::ldexp(1.0, -600)}
    });
    const auto result = matrix.multiply(std::vector<double>{std::ldexp(1.0, -500)});
    TOXAL_REQUIRE(result[0] == std::ldexp(1.0, -1100));
}

TOXAL_TEST(csr_matrix_vector_product_keeps_ieee_propagation_for_nonfinite_input) {
    using toxal::linalg::CsrMatrix;
    const auto matrix = CsrMatrix::from_triplets(1, 2, {
        {0, 0, 1.0}, {0, 1, 1.0}
    });
    const double infinity = std::numeric_limits<double>::infinity();
    const auto result = matrix.multiply(std::vector<double>{infinity, -infinity});
    TOXAL_REQUIRE(std::isnan(result[0]));
}


TOXAL_TEST(csr_matrix_vector_product_returns_infinity_for_unrepresentable_exact_result) {
    using toxal::linalg::CsrMatrix;
    const auto matrix = CsrMatrix::from_triplets(1, 1, {
        {0, 0, std::ldexp(1.0, 800)}
    });
    const auto result = matrix.multiply(std::vector<double>{std::ldexp(1.0, 400)});
    TOXAL_REQUIRE(std::isinf(result[0]));
    TOXAL_REQUIRE(result[0] > 0.0);
}


TOXAL_TEST(csr_exact_dot_rounds_positive_halfway_ties_to_even) {
    using toxal::linalg::CsrMatrix;
    const double largest = std::numeric_limits<double>::max();
    const auto matrix = CsrMatrix::from_triplets(1, 6, {
        {0,0,1.0}, {0,1,1.0}, {0,2,1.0},
        {0,3,1.0}, {0,4,1.0}, {0,5,1.0}
    });
    // The ordinary path overflows before the large terms cancel. The exact
    // result is 1 + 2^-53, exactly halfway between 1 and its successor.
    const auto result = matrix.multiply(std::vector<double>{
        largest, largest, -largest, -largest, 1.0, std::ldexp(1.0, -53)
    });
    TOXAL_REQUIRE(result[0] == 1.0);
}

TOXAL_TEST(csr_exact_dot_rounds_positive_halfway_to_even_upper_neighbor) {
    using toxal::linalg::CsrMatrix;
    const double largest = std::numeric_limits<double>::max();
    const auto matrix = CsrMatrix::from_triplets(1, 7, {
        {0,0,1.0}, {0,1,1.0}, {0,2,1.0}, {0,3,1.0},
        {0,4,1.0}, {0,5,1.0}, {0,6,1.0}
    });
    // 1 + 3*2^-53 is halfway between the first and second successors
    // of 1. The even significand is the upper neighbor.
    const auto result = matrix.multiply(std::vector<double>{
        largest, largest, -largest, -largest,
        1.0, std::ldexp(1.0, -52), std::ldexp(1.0, -53)
    });
    const double expected = std::nextafter(
        std::nextafter(1.0, 2.0), 2.0);
    TOXAL_REQUIRE(result[0] == expected);
}

TOXAL_TEST(csr_exact_dot_rounds_subnormal_halfway_cases_to_even) {
    using toxal::linalg::CsrMatrix;
    const double tiny = std::numeric_limits<double>::denorm_min();
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0,0,tiny}});
    const auto positive = matrix.multiply(std::vector<double>{0.5});
    const auto negative = CsrMatrix::from_triplets(1, 1, {{0,0,-tiny}})
        .multiply(std::vector<double>{0.5});
    TOXAL_REQUIRE(positive[0] == 0.0);
    TOXAL_REQUIRE(!std::signbit(positive[0]));
    TOXAL_REQUIRE(negative[0] == 0.0);
    TOXAL_REQUIRE(std::signbit(negative[0]));
}

TOXAL_TEST(csr_exact_dot_rounds_subnormal_upper_halfway_to_even) {
    using toxal::linalg::CsrMatrix;
    const double tiny = std::numeric_limits<double>::denorm_min();
    const auto matrix = CsrMatrix::from_triplets(1, 1, {{0,0,3.0*tiny}});
    const auto result = matrix.multiply(std::vector<double>{0.5});
    TOXAL_REQUIRE(result[0] == 2.0*tiny);
}

TOXAL_TEST(csr_exact_dot_obeys_binary64_overflow_rounding_boundary) {
    using toxal::linalg::CsrMatrix;
    const double largest = std::numeric_limits<double>::max();
    const auto matrix = CsrMatrix::from_triplets(1, 4, {
        {0,0,1.0}, {0,1,1.0}, {0,2,1.0}, {0,3,1.0}
    });
    const auto below = matrix.multiply(std::vector<double>{
        largest, largest, -largest, std::ldexp(1.0, 969)
    });
    TOXAL_REQUIRE(below[0] == largest);
    const auto at_midpoint = matrix.multiply(std::vector<double>{
        largest, largest, -largest, std::ldexp(1.0, 970)
    });
    TOXAL_REQUIRE(std::isinf(at_midpoint[0]));
    TOXAL_REQUIRE(at_midpoint[0] > 0.0);
}


TOXAL_TEST(csr_matrix_vector_product_recovers_nonzero_normal_residual_after_cancellation) {
    using toxal::linalg::CsrMatrix;
    const double large = std::ldexp(1.0, 500);
    const auto matrix = CsrMatrix::from_triplets(1, 4, {
        {0,0,1.0}, {0,1,1.0}, {0,2,1.0}, {0,3,1.0}
    });
    // The ordinary sum is 0.5 because 1.0 is lost beside 2^500.
    // The exact row dot product is 1.5, a nonzero normal result.
    const auto positive = matrix.multiply(std::vector<double>{
        large, 1.0, -large, 0.5
    });
    const auto negative = matrix.multiply(std::vector<double>{
        large, -1.0, -large, -0.5
    });
    TOXAL_REQUIRE(positive[0] == 1.5);
    TOXAL_REQUIRE(negative[0] == -1.5);
}

TOXAL_TEST(generalized_eigen_residual_is_safe_under_common_matrix_scaling) {
    using namespace toxal::linalg;
    // Both matrices are finite; at the high scale their Frobenius norms
    // (or the sum in the residual denominator) exceed double's range.
    // The eigenvalues and the mass-normalized vectors remain representable.
    for (double scale : {1.0, 1.0e-300, 1.0e308}) {
        const auto k=CsrMatrix::from_triplets(2,2,{
            {0,0,scale},{0,1,0.25*scale},{1,0,0.25*scale},{1,1,scale}});
        const auto m=CsrMatrix::from_triplets(2,2,{
            {0,0,scale},{1,1,scale}});
        const auto result=solve_symmetric_generalized_eigen(k,m);
        TOXAL_REQUIRE(result.converged);
        TOXAL_REQUIRE(result.eigenpairs.size()==2);
        TOXAL_REQUIRE_NEAR(result.eigenpairs[0].eigenvalue,0.75,1e-12);
        TOXAL_REQUIRE_NEAR(result.eigenpairs[1].eigenvalue,1.25,1e-12);
        for (const auto& pair:result.eigenpairs) {
            TOXAL_REQUIRE(std::isfinite(pair.relative_residual));
            TOXAL_REQUIRE(pair.relative_residual<1e-12);
            const auto mx=m.multiply(pair.eigenvector);
            double mass_norm=0.0;
            for (std::size_t i=0;i<mx.size();++i)
                mass_norm+=pair.eigenvector[i]*mx[i];
            TOXAL_REQUIRE_NEAR(mass_norm,1.0,1e-12);
        }
    }
}

TOXAL_TEST(generalized_eigen_residual_handles_frobenius_norm_overflow) {
    using namespace toxal::linalg;
    const auto k=CsrMatrix::from_triplets(4,4,{
        {0,0,1e308},{1,1,1e308},{2,2,1e308},{3,3,1e308}});
    const auto m=CsrMatrix::from_triplets(4,4,{
        {0,0,1e308},{1,1,1e308},{2,2,1e308},{3,3,1e308}});
    const auto result=solve_symmetric_generalized_eigen(k,m);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.eigenpairs.size()==4);
    for (const auto& pair:result.eigenpairs) {
        TOXAL_REQUIRE_NEAR(pair.eigenvalue,1.0,1e-12);
        TOXAL_REQUIRE(std::isfinite(pair.relative_residual));
        TOXAL_REQUIRE(pair.relative_residual<1e-12);
    }
}


TOXAL_TEST(csr_streaming_promotion_matches_triplet_reduction) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    using toxal::linalg::detail::StreamingCsrBuilder;
    std::vector<Triplet> input{{0, 63, 1e100}, {0, 63, 1.0}};
    for (std::size_t k = 0; k < 32; ++k) {
        input.push_back({0, k, static_cast<double>(k) + 0.5});
        input.push_back({3, k % 4U, 0.5});
    }
    input.push_back({0, 63, -1e100});
    input.push_back({0, 63, -0.125});
    input.push_back({0, 5, -5.5});
    StreamingCsrBuilder builder(4, 64, true);
    for (const auto& x : input) builder.add(x.row, x.column, x.value);
    const auto actual = std::move(builder).finish();
    TOXAL_REQUIRE(actual.exactly_equal(CsrMatrix::from_triplets(4, 64, input)));
    TOXAL_REQUIRE(actual.at(0, 63) == -0.125);
    TOXAL_REQUIRE(actual.at(0, 5) == 0.0);
}

TOXAL_TEST(csr_streaming_reports_deferred_overflow_before_publishing_matrix) {
    using toxal::linalg::detail::StreamingCsrBuilder;
    const auto highest = std::numeric_limits<double>::max();
    StreamingCsrBuilder builder(2, 2, true);
    builder.add(0, 0, highest);
    builder.add(0, 0, highest);
    builder.add(1, 1, 1.0);
    bool failed = false;
    try {
        (void)std::move(builder).finish();
    } catch (const std::overflow_error&) {
        failed = true;
    }
    TOXAL_REQUIRE(failed);
}

TOXAL_TEST(csr_dirichlet_projection_matches_triplet_path_for_all_masks) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    using toxal::linalg::detail::CsrDirichletProjection;
    constexpr std::size_t n=8;
    const auto input=CsrMatrix::from_triplets(n,n,{
        {0,0,2.0},{0,3,-4.0},{0,6,0.25},{0,6,0.5},{0,7,-0.125},
        {1,2,std::numeric_limits<double>::denorm_min()},{1,4,1.0},{1,4,-1.0},
        {2,0,-0.25},{2,7,3.0},{4,3,-2.0},{4,4,3.0},{4,7,1.0},{7,0,0.5}
    });
    for (unsigned mask=0; mask<(1U<<n); ++mask) {
        std::vector<bool> fixed(n);
        for (std::size_t i=0;i<n;++i) fixed[i]=(mask&(1U<<i))!=0;
        std::vector<Triplet> retained, crossing;
        input.for_each_nonzero([&](auto row,auto col,auto value) {
            if (!fixed[row]) (fixed[col] ? crossing : retained).push_back({row,col,value});
        });
        for (std::size_t i=0;i<n;++i) if (fixed[i]) retained.push_back({i,i,1.0});
        const auto [system,couplings]=CsrDirichletProjection::apply(input,fixed);
        TOXAL_REQUIRE(system.exactly_equal(CsrMatrix::from_triplets(n,n,retained)));
        TOXAL_REQUIRE(couplings.size()==crossing.size());
        for (std::size_t i=0;i<crossing.size();++i) {
            TOXAL_REQUIRE(couplings[i].row==crossing[i].row);
            TOXAL_REQUIRE(couplings[i].column==crossing[i].column);
            TOXAL_REQUIRE(couplings[i].value==crossing[i].value);
        }
    }
    const auto empty=CsrMatrix::from_triplets(0,0,{});
    TOXAL_REQUIRE(CsrDirichletProjection::apply(empty,{}).first.exactly_equal(empty));
}

TOXAL_TEST(csr_dirichlet_projection_rejects_incompatible_dimensions) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::detail::CsrDirichletProjection;
    const auto rejects=[](const auto& matrix,const std::vector<bool>& fixed) {
        try {
            (void)CsrDirichletProjection::apply(matrix,fixed);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    TOXAL_REQUIRE(rejects(CsrMatrix::from_triplets(2,3,{}),{false,false}));
    TOXAL_REQUIRE(rejects(CsrMatrix::from_triplets(2,2,{}),{false}));
}

TOXAL_TEST(csr_single_row_preserves_full_dot_numeric_policy) {
    using toxal::linalg::CsrMatrix;
    const double large = std::numeric_limits<double>::max();
    const double tiny = std::numeric_limits<double>::denorm_min();
    const auto a = CsrMatrix::from_triplets(5, 4, {
        {0,0,2.0}, {0,2,3.0},
        {1,0,large}, {1,1,1.0}, {1,2,-large},
        {2,3,tiny},
        {4,1,1.0}
    });
    const std::vector<double> finite{2.0,1.0,2.0,1.0};
    const auto full = a.multiply(finite);
    TOXAL_REQUIRE(full[1] == 1.0); // Overflow, cancellation, and exact fallback.
    TOXAL_REQUIRE(full[2] == tiny);
    TOXAL_REQUIRE(full[3] == 0.0); // Empty row.
    for (std::size_t row=0; row<a.rows(); ++row) {
        TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(a.multiply_row(row,finite)) ==
                     std::bit_cast<std::uint64_t>(full[row]));
    }
    auto nonfinite=finite;
    nonfinite[1]=std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(std::isnan(a.multiply_row(4,nonfinite)));
    TOXAL_REQUIRE(a.multiply_row(0,nonfinite)==full[0]);

    bool bad_row=false, bad_width=false;
    try { (void)a.multiply_row(a.rows(),finite); }
    catch (const std::out_of_range&) { bad_row=true; }
    try { (void)a.multiply_row(0,std::span(finite).first(3)); }
    catch (const std::invalid_argument&) { bad_width=true; }
    TOXAL_REQUIRE(bad_row && bad_width);
}

TOXAL_TEST(csr_combination_projects_exact_system_reaction_rows_and_boundary_edges) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    using toxal::linalg::detail::CsrDirichletProjection;
    constexpr std::size_t n=8;
    const double sub=std::numeric_limits<double>::denorm_min();
    const auto a=CsrMatrix::from_triplets(n,n,{
        {0,0,1.0},{0,1,-4.0},{0,7,2.0},{2,3,sub},
        {3,4,-1.0},{3,6,2.0},{4,1,4.0},{7,3,-4.0}
    });
    const auto b=CsrMatrix::from_triplets(n,n,{
        {0,0,3.0},{0,1,8.0},{1,0,1.0},{2,3,-sub},
        {4,3,-1.0},{4,7,2.0},{7,1,4.0},{7,3,8.0}
    });
    for (double sb : {0.5,-0.25,0.0}) {
        const auto full=CsrMatrix::linear_combination(a,1.0,b,sb);
        for (unsigned mask=0; mask<(1U<<n); ++mask) {
            std::vector<bool> fixed(n);
            std::vector<std::size_t> packed(n);
            std::size_t rows=0;
            for (std::size_t i=0;i<n;++i) {
                fixed[i]=(mask&(1U<<i))!=0;
                if (fixed[i]) packed[i]=rows++;
            }
            std::vector<Triplet> expected_reactions;
            full.for_each_nonzero([&](auto row,auto column,auto value) {
                if (fixed[row]) expected_reactions.push_back({packed[row],column,value});
            });
            const auto [system,couplings]=CsrDirichletProjection::apply(full,fixed);
            const auto result=CsrDirichletProjection::combine(a,1.0,b,sb,fixed);
            TOXAL_REQUIRE(result.system.exactly_equal(system));
            TOXAL_REQUIRE(result.reactions.exactly_equal(
                CsrMatrix::from_triplets(rows,n,expected_reactions)));
            TOXAL_REQUIRE(result.boundary_couplings.size()==couplings.size());
            for (std::size_t i=0;i<couplings.size();++i) {
                const auto& actual=result.boundary_couplings[i];
                const auto& expected=couplings[i];
                TOXAL_REQUIRE(actual.row==expected.row && actual.column==expected.column &&
                             actual.value==expected.value);
            }
        }
    }
}

TOXAL_TEST(csr_combination_rejects_overflow_even_on_replaced_rows) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::detail::CsrDirichletProjection;
    const auto a=CsrMatrix::from_triplets(2,2,{{1,0,std::numeric_limits<double>::max()}});
    const auto b=CsrMatrix::from_triplets(2,2,{});
    bool overflowed=false, mismatch=false;
    try {
        (void)CsrDirichletProjection::combine(a,2.0,b,0.0,{true,true});
    } catch (const std::overflow_error&) {
        overflowed=true;
    }
    try {
        (void)CsrDirichletProjection::combine(a,1.0,b,0.0,{false});
    } catch (const std::invalid_argument&) {
        mismatch=true;
    }
    TOXAL_REQUIRE(overflowed && mismatch);
}

TOXAL_TEST(csr_combination_exact_capacity_merge_matches_dense_oracle) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    constexpr std::size_t rows=19, cols=23;
    for (std::size_t seed=0; seed<29; ++seed) {
        std::vector<Triplet> lhs, rhs;
        std::vector<double> dense_a(rows*cols), dense_b(rows*cols);
        for (std::size_t r=0; r<rows; ++r) {
            for (std::size_t c=0; c<cols; ++c) {
                // Deliberate empty rows, disjoint entries and overlapping cancellation.
                if (r%7==0) continue;
                const auto pos=r*cols+c;
                const double x = (static_cast<int>((r*13+c*11+seed)%17)-8)*0.25;
                const double y = (static_cast<int>((r*3+c*5+seed)%13)-6)*0.5;
                if ((r+c+seed)%3!=0 && x!=0.0) {
                    lhs.push_back({r,c,x});
                    dense_a[pos]=x;
                }
                if ((2*r+c+seed)%5!=0) {
                    dense_b[pos]=c%3==0 ? 2*dense_a[pos] : y;
                    if (dense_b[pos]!=0.0) rhs.push_back({r,c,dense_b[pos]});
                }
            }
        }
        const auto a=CsrMatrix::from_triplets(rows,cols,lhs);
        const auto b=CsrMatrix::from_triplets(rows,cols,rhs);
        for (const double sa : {0.0,1.0,-4.0}) {
            for (const double sb : {-0.5,0.0,2.0}) {
                std::vector<Triplet> expected;
                for (std::size_t i=0; i<rows*cols; ++i) {
                    const double z=sa*dense_a[i]+sb*dense_b[i];
                    if (z!=0.0) expected.push_back({i/cols,i%cols,z});
                }
                TOXAL_REQUIRE(CsrMatrix::linear_combination(a,sa,b,sb).exactly_equal(
                    CsrMatrix::from_triplets(rows,cols,expected)));
            }
        }
        TOXAL_REQUIRE(CsrMatrix::linear_combination(a,1.0,a,-1.0).non_zeros()==0);
    }
    const auto empty=CsrMatrix::from_triplets(0,cols,{});
    TOXAL_REQUIRE(CsrMatrix::linear_combination(empty,1.0,empty,2.0).exactly_equal(empty));
}

TOXAL_TEST(csr_combination_keeps_denormals_and_rejects_late_lone_overflow) {
    using toxal::linalg::CsrMatrix;
    const double tiny=std::numeric_limits<double>::denorm_min();
    const auto a=CsrMatrix::from_triplets(5,3,{{0,1,1.0},{2,1,tiny},{4,2,1.0}});
    const auto b=CsrMatrix::from_triplets(5,3,{{0,1,1.0},{2,1,-tiny},{4,2,1.0}});
    const auto expected=CsrMatrix::from_triplets(5,3,{{2,1,2*tiny}});
    TOXAL_REQUIRE(CsrMatrix::linear_combination(a,1.0,b,-1.0).exactly_equal(expected));
    const auto huge=CsrMatrix::from_triplets(5,3,{{0,1,1.0},{4,0,std::numeric_limits<double>::max()}});
    bool overflow=false;
    try { (void)CsrMatrix::linear_combination(huge,2.0,b,-2.0); }
    catch (const std::overflow_error&) { overflow=true; }
    TOXAL_REQUIRE(overflow);
}

TOXAL_TEST(streamed_csr_product_preserves_canonical_roundoff_and_ieee_cases) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::detail::multiply_streamed_csr_combination;
    const auto big=std::numeric_limits<double>::max();
    const auto tiny=std::numeric_limits<double>::denorm_min();
    const auto a=CsrMatrix::from_triplets(8,7,{
        {0,0,big},{0,1,1},{0,2,-big},
        {1,4,tiny},{2,3,1},{3,5,1},{6,0,1},{6,2,2},{7,6,-1}});
    const auto b=CsrMatrix::from_triplets(8,7,{
        {0,3,0.25},{1,4,-tiny},{2,3,1},{5,3,-2},{6,1,3},{6,2,2}});
    const std::vector<double> finite{2,1,2,1,1,1,-0.0};
    auto nonfinite=finite;
    nonfinite[3]=std::numeric_limits<double>::quiet_NaN();
    nonfinite[5]=std::numeric_limits<double>::infinity();
    const auto expected_edge=CsrMatrix::linear_combination(a,1,b,-1).multiply(finite);
    TOXAL_REQUIRE(expected_edge[0]==0.75 && expected_edge[1]==2*tiny && expected_edge[2]==0.0);
    for (const auto& x : {finite,nonfinite}) {
        for (const auto sa : {0.0,0.5,1.0}) {
            for (const auto sb : {-1.0,0.0,2.0}) {
                const auto reference=CsrMatrix::linear_combination(a,sa,b,sb).multiply(x);
                const auto streamed=multiply_streamed_csr_combination(a,sa,b,sb,x);
                TOXAL_REQUIRE(streamed.size()==reference.size());
                for (std::size_t k=0; k<streamed.size(); ++k) {
                    if (std::isnan(reference[k])) TOXAL_REQUIRE(std::isnan(streamed[k]));
                    else TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(streamed[k])==
                                      std::bit_cast<std::uint64_t>(reference[k]));
                }
            }
        }
    }
    const auto empty=CsrMatrix::from_triplets(0,7,{});
    TOXAL_REQUIRE(multiply_streamed_csr_combination(empty,1,empty,1,finite).empty());
}

TOXAL_TEST(streamed_csr_validation_rejects_late_overflow_before_multiply) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::detail::multiply_streamed_csr_combination;
    using toxal::linalg::detail::validate_streamed_csr_combination;
    const auto a=CsrMatrix::from_triplets(4,3,{{0,0,1},{3,2,std::numeric_limits<double>::max()}});
    const auto b=CsrMatrix::from_triplets(4,3,{{1,1,1},{3,2,1}});
    bool overflow=false, width=false;
    try { validate_streamed_csr_combination(a,2,b,1); }
    catch (const std::overflow_error&) {overflow=true;}
    try { (void)multiply_streamed_csr_combination(a,1,b,1,std::vector<double>{1,2}); }
    catch (const std::invalid_argument&) {width=true;}
    TOXAL_REQUIRE(overflow && width);
}

TOXAL_TEST(streaming_csr_finish_counts_only_surviving_values_in_small_and_tree_rows) {
    using namespace toxal::linalg;
    constexpr std::size_t rows=5, cols=53;
    std::vector<Triplet> entries{{0,7,1.0},{0,6,-0.625},{0,5,0.25},
                                 {0,7,-1.0},{2,1,std::numeric_limits<double>::denorm_min()}};
    // A reverse insertion order crosses the tree fallback in two rows.
    // Entire row 3 cancels, while row 4 contains exactly-on-threshold entries.
    for (std::size_t j=37; j-- > 0;) {
        entries.push_back({3,j,1.0});
        entries.push_back({4,j,j%2==0 ? +0.75 : -0.625});
    }
    for (std::size_t j=0;j<37;++j) {
        entries.push_back({3,j,-1.0});
        if (j%3==0) entries.push_back({4,j,-0.125});
    }
    for (double tolerance:{0.0,0.25,0.625,0.75,1.0}) {
        detail::StreamingCsrBuilder builder(rows,cols,true);
        for (const auto& e:entries) builder.add(e.row,e.column,e.value);
        const auto reference=CsrMatrix::from_triplets(rows,cols,entries,tolerance);
        const auto result=std::move(builder).finish(tolerance);
        TOXAL_REQUIRE(result.exactly_equal(reference));
    }
}

TOXAL_TEST(streaming_csr_reservation_does_not_hide_deferred_overflow) {
    using namespace toxal::linalg;
    detail::StreamingCsrBuilder builder(4,3,true);
    const double max=std::numeric_limits<double>::max();
    builder.add(0,0,max);
    builder.add(0,0,max);
    builder.add(3,2,1.0);
    bool rejected=false;
    try { (void)std::move(builder).finish(); }
    catch (const std::overflow_error&) {rejected=true;}
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(nested_film_csr_matches_materialized_rounding_and_projection) {
    using namespace toxal::linalg;
    const double tiny=std::numeric_limits<double>::denorm_min();
    const auto a=CsrMatrix::from_triplets(6,6,{{0,0,1e16},{2,1,tiny},{3,5,1},{5,5,2}});
    const auto b=CsrMatrix::from_triplets(6,6,{{0,0,-1e16},{0,4,1},{2,1,-tiny},{5,0,-7}});
    const auto c=CsrMatrix::from_triplets(6,6,{{0,0,1},{0,4,-1},{2,1,tiny},{4,3,4},{5,5,-2}});
    const auto inner=CsrMatrix::linear_combination(b,1,c,1);
    const std::vector<bool> fixed{true,false,false,false,true,false};
    const std::vector<double> finite{1,1,1,-1,1,2};
    auto with_nan=finite;
    with_nan[4]=std::numeric_limits<double>::quiet_NaN();
    with_nan[5]=std::numeric_limits<double>::infinity();
    for (double scale : {-1., 0., .5, 1.}) {
        const auto merged=CsrMatrix::linear_combination(a,1,inner,scale);
        for (const auto& x : {finite,with_nan}) {
            const auto expected=merged.multiply(x);
            const auto actual=detail::multiply_streamed_csr_nested_sum(a,b,c,scale,x);
            for (std::size_t i=0;i<actual.size();++i) {
                if (std::isnan(expected[i])) TOXAL_REQUIRE(std::isnan(actual[i]));
                else TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(actual[i])==
                                  std::bit_cast<std::uint64_t>(expected[i]));
            }
        }
        const auto expected=detail::CsrDirichletProjection::combine(a,1,inner,scale,fixed);
        const auto actual=detail::CsrDirichletProjection::combine_nested(a,b,c,scale,fixed);
        TOXAL_REQUIRE(actual.system.exactly_equal(expected.system));
        TOXAL_REQUIRE(actual.reactions.exactly_equal(expected.reactions));
        TOXAL_REQUIRE(actual.boundary_couplings.size()==expected.boundary_couplings.size());
        for (std::size_t i=0;i<actual.boundary_couplings.size();++i) {
            const auto& l=actual.boundary_couplings[i];
            const auto& r=expected.boundary_couplings[i];
            TOXAL_REQUIRE(l.row==r.row && l.column==r.column && l.value==r.value);
        }
    }
}

TOXAL_TEST(nested_film_csr_rejects_inner_overflow_even_at_zero_outer_scale) {
    using namespace toxal::linalg;
    const auto zero=CsrMatrix::from_triplets(2,2,{});
    const auto huge=CsrMatrix::from_triplets(2,2,{{1,1,std::numeric_limits<double>::max()}});
    bool rejected=false;
    try { detail::validate_streamed_csr_nested_sum(zero,huge,huge,0.); }
    catch (const std::overflow_error&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
    rejected=false;
    try { (void)detail::CsrDirichletProjection::combine_nested(zero,huge,huge,0.,{false,true}); }
    catch (const std::overflow_error&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(csr_short_row_guard_matches_scaled_oracle_bit_for_bit) {
    using toxal::linalg::detail::canonical_csr_row_dot;
    using toxal::linalg::detail::canonical_csr_row_dot_scaled;
    std::mt19937_64 rng(0xc5a12f0b8829ULL);
    std::vector<std::size_t> ids(65);
    std::iota(ids.begin(), ids.end(), 0);
    std::vector<double> a(65), x(65);
    const auto check = [&](std::size_t n) {
        const auto values = std::span(a).first(n);
        const auto columns = std::span(ids).first(n);
        const auto expected = canonical_csr_row_dot_scaled(values, columns, x);
        const auto result = canonical_csr_row_dot(values, columns, x);
        if (std::isnan(expected)) TOXAL_REQUIRE(std::isnan(result));
        else TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(result) ==
                          std::bit_cast<std::uint64_t>(expected));
    };
    const auto sample = [&](int e) {
        const double m = (1. + static_cast<double>(rng() & 4095U) / 4096.);
        return std::ldexp((rng() & 1U) != 0U ? m : -m, e);
    };
    for (std::size_t row = 0; row < 20000; ++row) {
        const auto n = row % 66U; // Empty, one term, boundary and long rows.
        const int common_exp = static_cast<int>(rng() % 1981U)-990;
        for (std::size_t i = 0; i < n; ++i) {
            a[i] = sample(common_exp);
            x[i] = sample(row % 3U == 0U ? static_cast<int>(rng() % 1981U)-990 : 0);
        }
        if (n >= 4 && row % 4U == 0U) {
            a[1] = -a[0];
            x[1] = x[0];
            a[3] = std::ldexp(a[2], -53);
        }
        check(n);
    }
    a[0] = std::numeric_limits<double>::infinity();
    x[0] = 0.;
    check(1);
    a[0] = -0.;
    x[0] = 2.;
    check(1);
    a[0] = std::numeric_limits<double>::min();
    x[0] = 0.5;
    check(1);
}

TOXAL_TEST(csr_ordered_builder_matches_canonical_sparse_arrays_with_empty_rows) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::detail::OrderedCsrBuilder;
    const auto tiny=std::numeric_limits<double>::denorm_min();
    OrderedCsrBuilder rows(5,7,5);
    rows.end_row();
    rows.add(0,-2);
    rows.add(2,-0.0);
    rows.add(6,tiny);
    rows.end_row();
    rows.end_row();
    rows.add(4,1.25);
    rows.end_row();
    rows.end_row();
    const auto actual=std::move(rows).finish();
    const auto expected=CsrMatrix::from_triplets(5,7,{{1,0,-2},{1,2,-0.0},{1,6,tiny},{3,4,1.25}});
    TOXAL_REQUIRE(actual.exactly_equal(expected));
    TOXAL_REQUIRE(actual.non_zeros()==3);
}

TOXAL_TEST(csr_ordered_builder_rejects_malformed_rows_and_invalid_reservation) {
    using toxal::linalg::detail::OrderedCsrBuilder;
    OrderedCsrBuilder rows(2,3,2);
    const auto throws=[]<class Exception>(auto&& op) {
        try { op(); } catch (const Exception&) { return true; }
        return false;
    };
    TOXAL_REQUIRE(throws.operator()<std::logic_error>([&]{(void)std::move(rows).finish();}));
    TOXAL_REQUIRE(throws.operator()<std::invalid_argument>([&]{rows.add(1,std::numeric_limits<double>::infinity());}));
    rows.add(1,0.0);
    TOXAL_REQUIRE(throws.operator()<std::invalid_argument>([&]{rows.add(1,3.0);}));
    TOXAL_REQUIRE(throws.operator()<std::invalid_argument>([&]{rows.add(0,1.0);}));
    TOXAL_REQUIRE(throws.operator()<std::out_of_range>([&]{rows.add(3,4.0);}));
    rows.add(2,1.0);
    rows.end_row();
    rows.add(0,-3.5);
    TOXAL_REQUIRE(throws.operator()<std::length_error>([&]{rows.add(1,4.0);}));
    rows.end_row();
    TOXAL_REQUIRE(throws.operator()<std::out_of_range>([&]{rows.end_row();}));
    TOXAL_REQUIRE(throws.operator()<std::out_of_range>([&]{rows.add(0,4.0);}));
    TOXAL_REQUIRE(std::move(rows).finish().non_zeros()==2);
    TOXAL_REQUIRE(throws.operator()<std::length_error>([]{
        (void)OrderedCsrBuilder(std::numeric_limits<std::size_t>::max(),1,0);
    }));
    TOXAL_REQUIRE(throws.operator()<std::length_error>([]{
        (void)OrderedCsrBuilder(1,1,std::numeric_limits<std::size_t>::max());
    }));
}

TOXAL_TEST(csr_triplet_rows_are_canonical_and_duplicates_keep_input_order) {
    using namespace toxal::linalg;
    constexpr double large = 1e20;
    const auto ordered = CsrMatrix::from_triplets(6,5,{
        {1,0,.5},{1,3,large},{1,3,1},{1,3,-large},
        {3,0,2},{3,0,-.5},{3,2,large},{3,2,-large},{3,2,1},{3,4,.75}
    },.5);
    const auto unordered = CsrMatrix::from_triplets(6,5,{
        {3,4,.75},{1,3,large},{3,2,large},{3,0,2},{1,0,.5},
        {1,3,1},{3,2,-large},{1,3,-large},{3,2,1},{3,0,-.5}
    },.5);
    const auto expected = CsrMatrix::from_triplets(6,5,{{3,0,1.5},{3,2,1},{3,4,.75}});
    TOXAL_REQUIRE(ordered.exactly_equal(expected));
    TOXAL_REQUIRE(unordered.exactly_equal(expected));
    const std::vector<double> value{2,1,-1,2,0};
    TOXAL_REQUIRE(unordered.multiply(value)==std::vector<double>({0,0,0,2,0,0}));
}

TOXAL_TEST(csr_triplets_reject_intermediate_overflow_before_later_cancellation) {
    using namespace toxal::linalg;
    const auto big = std::numeric_limits<double>::max();
    for (const auto& input : {
        std::vector<Triplet>{{0,1,big},{0,1,big},{0,1,-big},{1,0,1}},
        std::vector<Triplet>{{0,1,big},{1,0,1},{0,1,big},{0,1,-big}}
    }) {
        bool rejected = false;
        try { (void)CsrMatrix::from_triplets(2,2,input); }
        catch (const std::overflow_error&) { rejected = true; }
        TOXAL_REQUIRE(rejected);
    }
}

TOXAL_TEST(csr_exact_significand_reads_across_all_limb_boundaries) {
    using toxal::linalg::detail::ExactAccumulator;
    using toxal::linalg::detail::extract_binary64_significand;
    ExactAccumulator words{};
    std::uint32_t pattern=0x47a6d129U;
    for (auto& word : words) {
        pattern=1664525U*pattern+1013904223U;
        word=pattern;
    }
    // Independent single-bit reference, including zero-padding past the end.
    for (std::size_t start=0;start<32U*words.size()+53U;++start) {
        std::uint64_t expected=0;
        for (unsigned i=0;i<53U;++i) {
            const auto bit=start+i;
            if (bit/32U<words.size() && (words[bit/32U] & (std::uint32_t{1}<<(bit%32U))))
                expected |= std::uint64_t{1}<<i;
        }
        TOXAL_REQUIRE(extract_binary64_significand(words,start)==expected);
    }
}

TOXAL_TEST(csr_exact_difference_keeps_long_borrows_and_ignores_equal_high_limbs) {
    using namespace toxal::linalg::detail;
    ExactAccumulator p{}, n{};
    p.back()=n.back()=0xfedca987U;
    TOXAL_REQUIRE(differing_limb_end(p,n)==0);
    TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(round_exact_difference(p,n))==0);

    // 2^1088 - 2^1074, a borrow into the upper differing limb. Scale
    // by 2^-2148 to get 16383 times the least positive subnormal.
    p[34]=1;
    n[33]=1U<<18U;
    TOXAL_REQUIRE(differing_limb_end(p,n)==35);
    TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(round_exact_difference(p,n))==16383);
    TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(round_exact_difference(n,p))==
                 ((std::uint64_t{1}<<63U)|16383U));

    // A difference below the first subnormal midpoint rounds to signed zero
    // when negative even though the high components are identical.
    p[34]=n[33]=0;
    n[0]=1;
    TOXAL_REQUIRE(std::bit_cast<std::uint64_t>(round_exact_difference(p,n))==
                 (std::uint64_t{1}<<63U));
}
