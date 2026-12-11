#include "test_framework.hpp"

#include "toxal/linalg/sparse_symmetric_eigen.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace {

using toxal::linalg::CsrMatrix;
using toxal::linalg::Triplet;

[[nodiscard]] CsrMatrix identity(const std::size_t dimension) {
    std::vector<Triplet> entries;
    for (std::size_t i = 0; i < dimension; ++i) entries.push_back({i, i, 1.0});
    return CsrMatrix::from_triplets(dimension, dimension, entries);
}

[[nodiscard]] double mass_inner(
    const std::vector<double>& left,
    const CsrMatrix& mass,
    const std::vector<double>& right) {
    const auto product = mass.multiply(right);
    double result = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i) result += left[i] * product[i];
    return result;
}

} // namespace

TOXAL_TEST(sparse_generalized_eigen_solves_diagonal_pencil_with_repeated_top_eigenvalue) {
    const auto stiffness = CsrMatrix::from_triplets(4, 4, {
        {0,0,10.0}, {1,1,8.0}, {2,2,5.0}, {3,3,2.0}
    });
    const auto mass = CsrMatrix::from_triplets(4, 4, {
        {0,0,2.0}, {1,1,2.0}, {2,2,1.0}, {3,3,1.0}
    });
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 3;
    options.max_subspace = 4;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.subspace_dimension == 4);
    TOXAL_REQUIRE(result.eigenpairs.size() == 3);
    TOXAL_REQUIRE_NEAR(result.eigenpairs[0].eigenvalue, 5.0, 1e-10);
    TOXAL_REQUIRE_NEAR(result.eigenpairs[1].eigenvalue, 5.0, 1e-10);
    TOXAL_REQUIRE_NEAR(result.eigenpairs[2].eigenvalue, 4.0, 1e-10);
    for (const auto& pair : result.eigenpairs) {
        TOXAL_REQUIRE(pair.relative_residual < 1e-11);
        TOXAL_REQUIRE_NEAR(mass_inner(pair.eigenvector, mass, pair.eigenvector), 1.0, 1e-10);
    }
    TOXAL_REQUIRE(std::abs(mass_inner(
        result.eigenpairs[0].eigenvector, mass, result.eigenpairs[1].eigenvector)) < 1e-10);
}

TOXAL_TEST(sparse_generalized_eigen_matches_dense_reference_on_coupled_spd_pencil) {
    const auto stiffness = CsrMatrix::from_triplets(5, 5, {
        {0,0,8.0}, {0,1,-1.0},
        {1,0,-1.0}, {1,1,7.0}, {1,2,-1.0},
        {2,1,-1.0}, {2,2,6.0}, {2,3,-0.5},
        {3,2,-0.5}, {3,3,5.0}, {3,4,-0.25},
        {4,3,-0.25}, {4,4,4.0}
    });
    const auto mass = CsrMatrix::from_triplets(5, 5, {
        {0,0,2.0}, {0,1,0.2},
        {1,0,0.2}, {1,1,2.2}, {1,2,0.1},
        {2,1,0.1}, {2,2,1.8}, {2,3,0.1},
        {3,2,0.1}, {3,3,1.7}, {3,4,0.05},
        {4,3,0.05}, {4,4,1.5}
    });
    const auto reference = toxal::linalg::solve_symmetric_generalized_eigen(
        stiffness, mass);
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 3;
    options.max_subspace = 5;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);

    TOXAL_REQUIRE(reference.converged);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.eigenpairs.size() == 3);
    for (std::size_t i = 0; i < result.eigenpairs.size(); ++i) {
        const auto& expected = reference.eigenpairs[reference.eigenpairs.size() - 1U - i];
        TOXAL_REQUIRE_NEAR(result.eigenpairs[i].eigenvalue, expected.eigenvalue, 1e-9);
        TOXAL_REQUIRE(result.eigenpairs[i].relative_residual < 1e-10);
    }
}

TOXAL_TEST(sparse_generalized_eigen_reports_unconverged_ritz_pairs_without_faking_success) {
    std::vector<Triplet> stiffness_entries;
    std::vector<Triplet> mass_entries;
    constexpr std::size_t dimension = 40;
    for (std::size_t i = 0; i < dimension; ++i) {
        stiffness_entries.push_back({i, i, static_cast<double>(dimension - i)});
        mass_entries.push_back({i, i, 1.0});
    }
    const auto stiffness = CsrMatrix::from_triplets(dimension, dimension, stiffness_entries);
    const auto mass = CsrMatrix::from_triplets(dimension, dimension, mass_entries);
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 2;
    options.max_subspace = 2;
    options.relative_tolerance = 1e-12;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);

    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.eigenpairs.size() == 2);
    TOXAL_REQUIRE(result.subspace_dimension == 2);
    TOXAL_REQUIRE(result.eigenpairs[0].relative_residual > options.relative_tolerance);
}

TOXAL_TEST(sparse_generalized_eigen_handles_dimensions_above_dense_reference_limit) {
    constexpr std::size_t dimension = 600;
    std::vector<Triplet> stiffness_entries;
    std::vector<Triplet> mass_entries;
    stiffness_entries.reserve(dimension);
    mass_entries.reserve(dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        stiffness_entries.push_back({i, i, static_cast<double>(dimension - i)});
        mass_entries.push_back({i, i, 1.0});
    }
    const auto stiffness = CsrMatrix::from_triplets(dimension, dimension, stiffness_entries);
    const auto mass = CsrMatrix::from_triplets(dimension, dimension, mass_entries);
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 2;
    options.max_subspace = 24;
    options.relative_tolerance = 1e-10;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);

    TOXAL_REQUIRE(result.eigenpairs.size() == 2);
    TOXAL_REQUIRE(result.subspace_dimension <= options.max_subspace);
    TOXAL_REQUIRE(result.operator_applications == result.subspace_dimension);
    TOXAL_REQUIRE(std::isfinite(result.eigenpairs.front().eigenvalue));
    TOXAL_REQUIRE(std::isfinite(result.eigenpairs.front().relative_residual));
}

TOXAL_TEST(sparse_generalized_eigen_rejects_invalid_dimensions_symmetry_and_options) {
    const auto identity_matrix = identity(3);
    bool rejected = false;
    try {
        (void)toxal::linalg::solve_sparse_symmetric_generalized_eigen(
            CsrMatrix::from_triplets(2, 2, {{0,0,1.0}}), identity_matrix);
    } catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);

    const auto nonsymmetric = CsrMatrix::from_triplets(2, 2, {
        {0,0,2.0}, {0,1,1.0}, {1,1,2.0}
    });
    rejected = false;
    try {
        (void)toxal::linalg::solve_sparse_symmetric_generalized_eigen(
            nonsymmetric, identity(2));
    } catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);

    const auto indefinite_mass = CsrMatrix::from_triplets(2, 2, {
        {0,0,1.0}, {1,1,-1.0}
    });
    rejected = false;
    try {
        (void)toxal::linalg::solve_sparse_symmetric_generalized_eigen(
            identity(2), indefinite_mass);
    } catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);

    auto options = toxal::linalg::SparseSymmetricEigenOptions{};
    options.max_subspace = 0;
    rejected = false;
    try {
        (void)toxal::linalg::solve_sparse_symmetric_generalized_eigen(
            identity_matrix, identity_matrix, options);
    } catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);
}


TOXAL_TEST(sparse_generalized_eigen_explores_complement_of_invariant_start) {
    // The deterministic first starting vector is proportional to (1, 1).
    // Its exact eigenvalue is 1, but (1, -1) has the largest eigenvalue 3.
    // A zero residual for the first vector alone is not sufficient.
    const auto stiffness = CsrMatrix::from_triplets(2, 2, {
        {0,0,2.0}, {0,1,-1.0}, {1,0,-1.0}, {1,1,2.0}
    });
    const auto mass = identity(2);
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 1;
    options.max_subspace = 2;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.subspace_dimension == 2);
    TOXAL_REQUIRE(result.operator_applications == 2);
    TOXAL_REQUIRE(result.eigenpairs.size() == 1);
    TOXAL_REQUIRE_NEAR(result.eigenpairs[0].eigenvalue, 3.0, 1e-12);
    TOXAL_REQUIRE(result.eigenpairs[0].relative_residual < 1e-12);
    TOXAL_REQUIRE_NEAR(mass_inner(result.eigenpairs[0].eigenvector,
        mass, result.eigenpairs[0].eigenvector), 1.0, 1e-12);
}

TOXAL_TEST(sparse_generalized_eigen_restarts_with_nondiagonal_mass_metric) {
    // Both matrices share eigenvectors (1,1) and (1,-1).
    // K(1,1)=4(1,1), M(1,1)=4(1,1): lambda=1.
    // K(1,-1)=6(1,-1), M(1,-1)=2(1,-1): lambda=3.
    // The recovered dominant M-normalized vector is +/- (0.5,-0.5).
    const auto stiffness = CsrMatrix::from_triplets(2, 2, {
        {0,0,5.0}, {0,1,-1.0}, {1,0,-1.0}, {1,1,5.0}
    });
    const auto mass = CsrMatrix::from_triplets(2, 2, {
        {0,0,3.0}, {0,1,1.0}, {1,0,1.0}, {1,1,3.0}
    });
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 1;
    options.max_subspace = 2;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.subspace_dimension == 2);
    TOXAL_REQUIRE(result.operator_applications == 2);
    TOXAL_REQUIRE(result.eigenpairs.size() == 1);
    const auto& pair = result.eigenpairs.front();
    TOXAL_REQUIRE_NEAR(pair.eigenvalue, 3.0, 1e-12);
    TOXAL_REQUIRE(pair.relative_residual < 1e-12);
    TOXAL_REQUIRE(pair.eigenvector.size() == 2);
    const double x = pair.eigenvector[0];
    const double y = pair.eigenvector[1];
    TOXAL_REQUIRE_NEAR(std::abs(x), 0.5, 1e-12);
    TOXAL_REQUIRE_NEAR(x + y, 0.0, 1e-12);
    TOXAL_REQUIRE_NEAR(3.0*x*x + 2.0*x*y + 3.0*y*y, 1.0, 1e-12);
    TOXAL_REQUIRE_NEAR(5.0*x - y - pair.eigenvalue*(3.0*x + y), 0.0, 1e-12);
    TOXAL_REQUIRE_NEAR(5.0*y - x - pair.eigenvalue*(x + 3.0*y), 0.0, 1e-12);
}

TOXAL_TEST(sparse_generalized_eigen_certifies_residual_when_matrix_norm_overflows) {
    // The Frobenius norm of K is 2e308 (outside double range),
    // but lambda=10 and the M-normalized eigenvector are representable.
    const auto stiffness = CsrMatrix::from_triplets(4, 4, {
        {0,0,1e308}, {1,1,1e308}, {2,2,1e308}, {3,3,1e308}
    });
    const auto mass = CsrMatrix::from_triplets(4, 4, {
        {0,0,1e307}, {1,1,1e307}, {2,2,1e307}, {3,3,1e307}
    });
    toxal::linalg::SparseSymmetricEigenOptions options;
    options.max_modes = 1;
    options.max_subspace = 1;
    const auto result = toxal::linalg::solve_sparse_symmetric_generalized_eigen(
        stiffness, mass, options);
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.eigenpairs.size() == 1);
    TOXAL_REQUIRE_NEAR(result.eigenpairs[0].eigenvalue, 10.0, 1e-10);
    TOXAL_REQUIRE(std::isfinite(result.eigenpairs[0].relative_residual));
    TOXAL_REQUIRE(result.eigenpairs[0].relative_residual < 1e-12);
    TOXAL_REQUIRE_NEAR(mass_inner(result.eigenpairs[0].eigenvector,
        mass, result.eigenpairs[0].eigenvector), 1.0, 1e-12);
}
