#include "toxal/physics/maxwell_cavity_sparse_3d.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace toxal::physics {
namespace {

using Edge = fem::Edge3D;
using linalg::CsrMatrix;
using linalg::Triplet;

struct GradientData {
    CsrMatrix incidence;
    CsrMatrix gram;
    std::size_t potential_count{};
    std::size_t boundary_component_count{};
};

// Disjoint sets for mesh connectivity and connected PEC boundary surfaces.
struct Components {
    std::vector<std::size_t> parent;
    explicit Components(std::size_t n) : parent(n) {
        std::iota(parent.begin(), parent.end(), std::size_t{0});
    }
    std::size_t root(std::size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void join(std::size_t a, std::size_t b) {
        a = root(a); b = root(b);
        if (a != b) parent[std::max(a, b)] = std::min(a, b);
    }
};

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Maxwell cavity dot-product dimension mismatch.");
    }
    double sum = 0.0;
    double correction = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double product = a[i] * b[i];
        const double adjusted = product - correction;
        const double next = sum + adjusted;
        correction = (next - sum) - adjusted;
        sum = next;
    }
    if (!std::isfinite(sum)) {
        throw std::overflow_error("Maxwell cavity dot product overflow.");
    }
    return sum;
}

double norm(const std::vector<double>& x) {
    double value = 0.0;
    for (const double entry : x) {
        if (!std::isfinite(entry)) {
            throw std::overflow_error("Maxwell cavity vector is nonfinite.");
        }
        value = std::hypot(value, entry);
    }
    return value;
}

void add_scaled(std::vector<double>& y, const double scale,
                const std::vector<double>& x) {
    if (y.size() != x.size() || !std::isfinite(scale)) {
        throw std::invalid_argument("Invalid Maxwell cavity vector update.");
    }
    for (std::size_t i = 0; i < y.size(); ++i) {
        y[i] = std::fma(scale, x[i], y[i]);
        if (!std::isfinite(y[i])) {
            throw std::overflow_error("Maxwell cavity vector update overflow.");
        }
    }
}

double mass_norm(const std::vector<double>& x, const std::vector<double>& mx) {
    const double squared = dot(x, mx);
    if (squared >= 0.0) return std::sqrt(squared);

    // A positive-semidefinite quadratic form can become slightly negative
    // after cancellation when a Krylov residual is nearly dependent.
    // Compare against the absolute dot-product scale before declaring a
    // genuinely invalid mass norm.
    double scale = 0.0;
    double scaled_absolute_sum = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double term = std::abs(x[i]) * std::abs(mx[i]);
        if (!std::isfinite(term)) {
            throw std::overflow_error("Maxwell cavity M-norm error scale overflow.");
        }
        if (term > scale) {
            scaled_absolute_sum = scaled_absolute_sum * (scale / term) + 1.0;
            scale = term;
        } else if (term > 0.0) {
            scaled_absolute_sum += term / scale;
        }
    }
    if (scale > 0.0 &&
        std::abs(squared) / scale <=
            256.0 * std::numeric_limits<double>::epsilon() * scaled_absolute_sum) {
        return 0.0;
    }
    throw std::runtime_error("Maxwell cavity M norm is genuinely negative.");
}

double frobenius_norm(const CsrMatrix& matrix) {
    double value = 0.0;
    matrix.for_each_nonzero([&](std::size_t, std::size_t, const double entry) {
        value = std::hypot(value, entry);
    });
    return value;
}

void validate_symmetric(const CsrMatrix& matrix, const char* label) {
    if (matrix.rows() == 0U || matrix.rows() != matrix.columns()) {
        throw std::invalid_argument(std::string(label) + " must be non-empty and square.");
    }
    double scale = 0.0;
    matrix.for_each_nonzero([&](std::size_t, std::size_t, const double value) {
        scale = std::max(scale, std::abs(value));
    });
    const double tolerance = 128.0 * std::numeric_limits<double>::epsilon() * scale;
    bool symmetric = true;
    matrix.for_each_nonzero([&](const std::size_t row, const std::size_t column,
                                const double value) {
        if (std::abs(value - matrix.at(column, row)) > tolerance) {
            symmetric = false;
        }
    });
    if (!symmetric) {
        throw std::invalid_argument(std::string(label) + " must be symmetric.");
    }
}

std::vector<Edge> all_mesh_edges(const fem::TetrahedralMesh3D& mesh) {
    std::set<Edge> unique;
    for (const auto& cell : mesh.elements) {
        for (const auto& local : fem::tetrahedron_local_edges) {
            unique.insert({
                std::min(cell[local[0]], cell[local[1]]),
                std::max(cell[local[0]], cell[local[1]])
            });
        }
    }
    return std::vector<Edge>(unique.begin(), unique.end());
}

std::vector<std::size_t> all_free_edges(
    const fem::TetrahedralMesh3D& mesh, const std::vector<Edge>& edges) {
    std::set<Edge> pec;
    for (const auto& face : fem::extract_boundary_faces_3d(mesh)) {
        for (std::size_t i = 0; i < 3U; ++i) {
            for (std::size_t j = i + 1U; j < 3U; ++j) {
                pec.insert({
                    std::min(face[i], face[j]),
                    std::max(face[i], face[j])
                });
            }
        }
    }
    std::vector<std::size_t> free;
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (!pec.contains(edges[i])) free.push_back(i);
    }
    return free;
}

GradientData build_gradient(
    const fem::TetrahedralMesh3D& mesh,
    const MaxwellCavityMatrices3D& matrices) {
    const std::size_t invalid = std::numeric_limits<std::size_t>::max();
    const auto node_count = mesh.nodes.size();
    std::vector<unsigned char> boundary(node_count, 0U);
    Components volume(node_count), surface(node_count);
    for (const auto& edge : matrices.edges) volume.join(edge[0], edge[1]);
    for (const auto& face : fem::extract_boundary_faces_3d(mesh)) {
        for (const auto node : face) boundary[node] = 1U;
        surface.join(face[0], face[1]);
        surface.join(face[0], face[2]);
    }

    // A scalar potential must be constant on every connected PEC surface,
    // not necessarily the same constant on all surfaces. Fix one surface
    // per connected volume to zero to remove the constant gauge.
    std::vector<std::size_t> potential_index(node_count, invalid);
    std::vector<std::size_t> surface_index(node_count, invalid);
    std::vector<unsigned char> anchored(node_count, 0U);
    std::size_t potential_count = 0U;
    for (std::size_t node = 0; node < node_count; ++node) {
        if (boundary[node] == 0U) potential_index[node] = potential_count++;
    }
    const auto interior_count = potential_count;
    for (std::size_t node = 0; node < node_count; ++node) {
        if (boundary[node] == 0U || surface.root(node) != node) continue;
        const auto component = volume.root(node);
        if (anchored[component] == 0U) {
            anchored[component] = 1U;
        } else {
            surface_index[node] = potential_count++;
        }
    }
    for (std::size_t node = 0; node < node_count; ++node) {
        if (anchored[volume.root(node)] == 0U) {
            throw std::invalid_argument("PEC mesh component has no boundary surface.");
        }
        if (boundary[node] != 0U) {
            potential_index[node] = surface_index[surface.root(node)];
        }
    }

    std::vector<Triplet> entries;
    if (matrices.free_edges.size() > std::numeric_limits<std::size_t>::max() / 2U) {
        throw std::length_error("Maxwell cavity gradient incidence is too large.");
    }
    entries.reserve(2U * matrices.free_edges.size());
    for (std::size_t row = 0; row < matrices.free_edges.size(); ++row) {
        const auto& edge = matrices.edges[matrices.free_edges[row]];
        const auto left = potential_index[edge[0]], right = potential_index[edge[1]];
        if (left == right) continue;
        if (left != invalid) entries.push_back({row, left, -1.0});
        if (right != invalid) entries.push_back({row, right, 1.0});
    }
    CsrMatrix incidence = CsrMatrix::from_triplets(
        matrices.free_edges.size(), potential_count, entries);
    if (potential_count == 0U) {
        return {std::move(incidence), CsrMatrix{}, 0U, 0U};
    }

    struct NodeSign { std::size_t node{}; double sign{}; };
    std::vector<std::vector<NodeSign>> edge_nodes(matrices.free_edges.size());
    incidence.for_each_nonzero([&](const std::size_t edge,
                                   const std::size_t node,
                                   const double sign) {
        edge_nodes[edge].push_back({node, sign});
    });

    if (matrices.mass.non_zeros() > std::numeric_limits<std::size_t>::max() / 4U) {
        throw std::length_error("Maxwell cavity gradient Gram matrix is too large.");
    }
    std::vector<Triplet> gram_entries;
    gram_entries.reserve(4U * matrices.mass.non_zeros());
    matrices.mass.for_each_nonzero([&](const std::size_t row,
                                       const std::size_t column,
                                       const double value) {
        for (const auto& left : edge_nodes[row]) {
            for (const auto& right : edge_nodes[column]) {
                const double entry = left.sign * value * right.sign;
                if (!std::isfinite(entry)) {
                    throw std::overflow_error("Maxwell cavity gradient Gram entry overflow.");
                }
                if (entry != 0.0) gram_entries.push_back({left.node, right.node, entry});
            }
        }
    });
    CsrMatrix gram = CsrMatrix::from_triplets(
        potential_count, potential_count, gram_entries);
    for (const double value : gram.diagonal()) {
        if (!(value > 0.0) || !std::isfinite(value)) {
            throw std::invalid_argument("Discrete PEC gradient Gram matrix is not positive definite.");
        }
    }
    return {std::move(incidence), std::move(gram), potential_count,
            potential_count - interior_count};
}

std::uint64_t splitmix64(std::uint64_t& state) {
    std::uint64_t value = (state += 0x9e3779b97f4a7c15ULL);
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

void project_gradient(
    std::vector<double>& vector,
    const GradientData& gradient,
    const CsrMatrix& mass,
    const linalg::SolverOptions& options,
    MaxwellCavitySparseResult3D& result) {
    if (gradient.potential_count == 0U) return;

    const auto mv = mass.multiply(vector);
    std::vector<double> rhs(gradient.potential_count, 0.0);
    gradient.incidence.for_each_nonzero(
        [&](const std::size_t edge, const std::size_t node, const double sign) {
            rhs[node] += sign * mv[edge];
        });
    if (norm(rhs) == 0.0) return;

    const auto solve = linalg::solve_conjugate_gradient(
        gradient.gram, rhs, options);
    result.projection_solve_iterations += solve.iterations;
    if (!solve.converged) {
        throw std::runtime_error(
            "Maxwell discrete-gradient projection failed: " + solve.message);
    }
    const auto correction = gradient.incidence.multiply(solve.solution);
    for (std::size_t i = 0; i < vector.size(); ++i) {
        vector[i] -= correction[i];
        if (!std::isfinite(vector[i])) {
            throw std::overflow_error("Maxwell gradient projection overflow.");
        }
    }
}

} // namespace

MaxwellCavitySparseResult3D solve_maxwell_cavity_shift_invert_3d(
    const fem::TetrahedralMesh3D& mesh,
    const MaxwellCavityMatrices3D& matrices,
    const MaxwellCavitySparseOptions3D& options) {
    if (options.max_modes == 0U || options.max_subspace == 0U ||
        options.max_subspace > 512U || options.max_shift_iterations == 0U ||
        options.max_projection_iterations == 0U ||
        !std::isfinite(options.shift_scale) || !(options.shift_scale > 0.0) ||
        !std::isfinite(options.relative_tolerance) ||
        !(options.relative_tolerance > 0.0) || options.relative_tolerance >= 1.0 ||
        !std::isfinite(options.shift_solve_relative_tolerance) ||
        !(options.shift_solve_relative_tolerance > 0.0) ||
        options.shift_solve_relative_tolerance >= 1.0 ||
        !std::isfinite(options.projection_relative_tolerance) ||
        !(options.projection_relative_tolerance > 0.0) ||
        options.projection_relative_tolerance >= 1.0 ||
        !std::isfinite(options.nullspace_relative_tolerance) ||
        !(options.nullspace_relative_tolerance > 0.0) ||
        options.nullspace_relative_tolerance >= 1.0 ||
        !std::isfinite(options.breakdown_tolerance) ||
        !(options.breakdown_tolerance > 0.0) || options.breakdown_tolerance >= 1.0) {
        throw std::invalid_argument("Invalid sparse Maxwell cavity options.");
    }

    mesh.validate();
    const auto expected_edges = all_mesh_edges(mesh);
    const auto expected_free = all_free_edges(mesh, expected_edges);
    if (matrices.edges != expected_edges || matrices.free_edges != expected_free ||
        matrices.free_edges.size() != matrices.stiffness.rows() ||
        matrices.stiffness.rows() != matrices.mass.rows() ||
        matrices.stiffness.columns() != matrices.mass.columns()) {
        throw std::invalid_argument("Maxwell cavity matrices do not match the PEC mesh topology.");
    }
    validate_symmetric(matrices.stiffness, "Maxwell cavity stiffness");
    validate_symmetric(matrices.mass, "Maxwell cavity mass");

    const auto kd = matrices.stiffness.diagonal();
    const auto md = matrices.mass.diagonal();
    double spectral_scale = 0.0;
    for (std::size_t i = 0; i < kd.size(); ++i) {
        if (!(md[i] > 0.0) || !std::isfinite(md[i]) ||
            !std::isfinite(kd[i]) || kd[i] < 0.0) {
            throw std::invalid_argument("Maxwell cavity requires non-negative K and positive M diagonals.");
        }
        spectral_scale = std::max(spectral_scale, kd[i] / md[i]);
    }
    if (!(spectral_scale > 0.0) || !std::isfinite(spectral_scale)) {
        throw std::invalid_argument("Maxwell cavity has no positive stiffness scale.");
    }

    MaxwellCavitySparseResult3D result;
    const GradientData gradient = build_gradient(mesh, matrices);
    result.gradient_nullspace_dimension = gradient.potential_count;
    result.boundary_component_gradient_dimension = gradient.boundary_component_count;
    const std::size_t n = matrices.stiffness.rows();
    if (gradient.potential_count >= n || n - gradient.potential_count < options.max_modes) {
        throw std::invalid_argument("Too few non-gradient Maxwell edge degrees of freedom.");
    }
    const std::size_t complement_dimension = n - gradient.potential_count;
    const std::size_t subspace_limit = std::min(options.max_subspace, complement_dimension);
    if (subspace_limit < options.max_modes) {
        throw std::invalid_argument("Krylov subspace is smaller than the requested mode count.");
    }
    const std::size_t start_count = std::min(subspace_limit, options.max_modes + 2U);

    result.shift = options.shift_scale * spectral_scale;
    result.nullspace_cutoff = options.nullspace_relative_tolerance * spectral_scale;
    if (!(result.shift > 0.0) || !std::isfinite(result.shift) ||
        !(result.nullspace_cutoff > 0.0) || !std::isfinite(result.nullspace_cutoff)) {
        throw std::overflow_error("Maxwell cavity shift or nullspace cutoff overflow.");
    }
    const CsrMatrix shifted = CsrMatrix::linear_combination(
        matrices.stiffness, 1.0, matrices.mass, result.shift);

    linalg::SolverOptions shift_options;
    shift_options.max_iterations = options.max_shift_iterations;
    shift_options.relative_tolerance = options.shift_solve_relative_tolerance;
    shift_options.absolute_tolerance = 0.0;
    shift_options.preconditioner = linalg::PreconditionerType::Jacobi;

    linalg::SolverOptions projection_options;
    projection_options.max_iterations = options.max_projection_iterations;
    projection_options.relative_tolerance = options.projection_relative_tolerance;
    projection_options.absolute_tolerance = 0.0;
    projection_options.preconditioner = linalg::PreconditionerType::Jacobi;

    std::vector<std::vector<double>> basis;
    std::vector<std::vector<double>> mass_basis;
    basis.reserve(subspace_limit);
    mass_basis.reserve(subspace_limit);

    std::uint64_t random_state = 0x4e4f56415f4d4158ULL;
    for (std::size_t seed = 0; seed < start_count; ++seed) {
        bool accepted = false;
        for (std::size_t attempt = 0; attempt < 16U * start_count + 8U; ++attempt) {
            std::vector<double> candidate(n);
            for (double& value : candidate) {
                value = (splitmix64(random_state) & 1ULL) != 0ULL ? 1.0 : -1.0;
            }
            project_gradient(candidate, gradient, matrices.mass, projection_options, result);
            auto mc = matrices.mass.multiply(candidate);
            const double initial_norm = mass_norm(candidate, mc);
            if (!(initial_norm > 0.0)) continue;

            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t j = 0; j < basis.size(); ++j) {
                    const double coefficient = dot(basis[j], mc);
                    add_scaled(candidate, -coefficient, basis[j]);
                    add_scaled(mc, -coefficient, mass_basis[j]);
                }
            }
            // Orthogonal subtraction may leave a small residual and amplify
            // the relative gradient leakage. Project that residual, not just
            // the original starting vector, before normalization.
            project_gradient(candidate, gradient, matrices.mass, projection_options, result);
            mc = matrices.mass.multiply(candidate);
            for (std::size_t j=0;j<basis.size();++j) {
                const double coefficient=dot(basis[j],mc);
                add_scaled(candidate,-coefficient,basis[j]);
                add_scaled(mc,-coefficient,mass_basis[j]);
            }
            mc = matrices.mass.multiply(candidate);
            const double residual_norm = mass_norm(candidate, mc);
            if (!(residual_norm > options.breakdown_tolerance * initial_norm)) continue;

            const double inverse_norm = 1.0 / residual_norm;
            for (double& value : candidate) value *= inverse_norm;
            mc = matrices.mass.multiply(candidate);
            basis.push_back(std::move(candidate));
            mass_basis.push_back(std::move(mc));
            accepted = true;
            break;
        }
        if (!accepted) {
            throw std::runtime_error("Unable to construct independent M-orthonormal Maxwell starting vectors.");
        }
    }

    std::size_t processed = 0U;
    for (std::size_t current = 0; current < basis.size() &&
         current < subspace_limit; ++current) {
        const auto& rhs = mass_basis[current];
        const auto solve = linalg::solve_conjugate_gradient(shifted, rhs, shift_options);
        result.shift_solve_iterations += solve.iterations;
        if (!solve.converged) {
            throw std::runtime_error("Maxwell shift-invert solve failed: " + solve.message);
        }

        auto transformed = solve.solution;
        project_gradient(transformed, gradient, matrices.mass, projection_options, result);
        auto mt = matrices.mass.multiply(transformed);
        const double initial_norm = mass_norm(transformed, mt);
        if (!(initial_norm > 0.0)) {
            throw std::runtime_error("Maxwell shift-invert produced a zero vector.");
        }

        auto candidate = transformed;
        auto mc = mt;
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t j = 0; j < basis.size(); ++j) {
                const double coefficient = dot(basis[j], mc);
                add_scaled(candidate, -coefficient, basis[j]);
                add_scaled(mc, -coefficient, mass_basis[j]);
            }
        }
        // A large shift makes Krylov residuals nearly dependent. Reproject
        // after subtraction so cancellation cannot magnify gradient leakage
        // into a normalized spurious search direction.
        project_gradient(candidate, gradient, matrices.mass, projection_options, result);
        mc=matrices.mass.multiply(candidate);
        for (std::size_t j=0;j<basis.size();++j) {
            const double coefficient=dot(basis[j],mc);
            add_scaled(candidate,-coefficient,basis[j]);
            add_scaled(mc,-coefficient,mass_basis[j]);
        }
        mc = matrices.mass.multiply(candidate);
        const double residual_norm = mass_norm(candidate, mc);
        if (residual_norm > options.breakdown_tolerance * initial_norm &&
            basis.size() < subspace_limit) {
            const double inverse_norm = 1.0 / residual_norm;
            for (double& value : candidate) value *= inverse_norm;
            mc = matrices.mass.multiply(candidate);
            basis.push_back(std::move(candidate));
            mass_basis.push_back(std::move(mc));
        }
        ++processed;
    }

    if (processed != basis.size()) {
        throw std::runtime_error("Maxwell Krylov basis was not fully processed.");
    }
    result.subspace_dimension = basis.size();
    result.operator_applications = processed;

    // The shift-invert operator generates the bounded search basis, but
    // extract the physical spectrum directly from Q^T K Q, Q^T M Q.
    // Inverting a projected shift-invert Ritz value and subtracting shift
    // loses accuracy (and can invent a negative eigenvalue) when shift
    // greatly exceeds a physical eigenvalue. Using the original pencil
    // also avoids assuming that finite-precision M-orthogonalization is exact.
    const auto dim=basis.size();
    if (dim > std::numeric_limits<std::size_t>::max() / dim) {
        throw std::length_error("Maxwell projected eigenproblem is too large.");
    }
    std::vector<double> dense_k(dim*dim),dense_m(dim*dim);
    for (std::size_t column=0; column<dim; ++column) {
        const auto k_column=matrices.stiffness.multiply(basis[column]);
        for (std::size_t row=0; row<dim; ++row) {
            dense_k[row*dim+column]=dot(basis[row],k_column);
            dense_m[row*dim+column]=dot(basis[row],mass_basis[column]);
        }
    }
    const auto symmetric_projection=[dim](const std::vector<double>& dense) {
        std::vector<Triplet> entries;
        entries.reserve(dim*dim);
        for (std::size_t row=0; row<dim; ++row) {
            for (std::size_t column=row; column<dim; ++column) {
                const double value=0.5*dense[row*dim+column]+
                                   0.5*dense[column*dim+row];
                if (!std::isfinite(value)) {
                    throw std::overflow_error("Maxwell projected pencil is nonfinite.");
                }
                if (value!=0.0) {
                    entries.push_back({row,column,value});
                    if (row!=column) entries.push_back({column,row,value});
                }
            }
        }
        return CsrMatrix::from_triplets(dim,dim,entries);
    };
    const auto projected_k=symmetric_projection(dense_k);
    const auto projected_m=symmetric_projection(dense_m);
    linalg::SymmetricEigenOptions dense_options;
    dense_options.max_dimension = 512U;
    dense_options.max_sweeps = 120U;
    dense_options.relative_tolerance = 1.0e-13;
    const auto projected = linalg::solve_symmetric_generalized_eigen(
        projected_k,projected_m,dense_options);

    const double k_norm = frobenius_norm(matrices.stiffness);
    const double m_norm = frobenius_norm(matrices.mass);
    if (!std::isfinite(k_norm) || !std::isfinite(m_norm) || !(m_norm > 0.0)) {
        throw std::overflow_error("Maxwell cavity matrix norm is outside the supported range.");
    }
    bool residuals_converged = projected.converged;
    for (std::size_t offset = 0;
         offset < projected.eigenpairs.size() && result.modes.size() < options.max_modes;
         ++offset) {
        const auto& ritz = projected.eigenpairs[offset];
        const double lambda = ritz.eigenvalue;
        if (!std::isfinite(lambda)) {
            throw std::overflow_error("Maxwell physical Ritz value is nonfinite.");
        }
        if (lambda < -result.nullspace_cutoff) {
            throw std::runtime_error("Maxwell curl operator has a negative physical eigenvalue.");
        }
        if (lambda <= result.nullspace_cutoff) {
            ++result.additional_zero_modes_detected;
            continue;
        }

        std::vector<double> x(n, 0.0);
        for (std::size_t j = 0; j < basis.size(); ++j) {
            add_scaled(x, ritz.eigenvector[j], basis[j]);
        }
        auto mx = matrices.mass.multiply(x);
        const double x_norm = mass_norm(x, mx);
        if (!(x_norm > 0.0) || !std::isfinite(x_norm)) {
            throw std::runtime_error("Maxwell Ritz vector has invalid M norm.");
        }
        const double inverse_norm = 1.0 / x_norm;
        for (double& value : x) value *= inverse_norm;

        const auto kx = matrices.stiffness.multiply(x);
        mx = matrices.mass.multiply(x);
        std::vector<double> residual(n);
        for (std::size_t i = 0; i < n; ++i) residual[i] = kx[i] - lambda * mx[i];
        const double numerator = norm(residual);
        const double denominator = (k_norm + std::abs(lambda) * m_norm) * norm(x);
        if (!std::isfinite(denominator)) {
            throw std::overflow_error("Maxwell cavity residual normalization overflow.");
        }
        const double relative_residual = denominator > 0.0
            ? numerator / denominator : numerator;
        if (!std::isfinite(relative_residual)) {
            throw std::overflow_error("Maxwell Ritz residual is nonfinite.");
        }
        if (relative_residual > options.relative_tolerance) residuals_converged = false;

        const auto largest = std::max_element(
            x.begin(), x.end(), [](const double a, const double b) {
                return std::abs(a) < std::abs(b);
            });
        if (largest != x.end() && *largest < 0.0) {
            for (double& value : x) value = -value;
        }

        MaxwellCavityMode3D mode;
        mode.vacuum_wavenumber_squared = lambda;
        mode.frequency_hz = 299792458.0 /
            (2.0 * std::numbers::pi) * std::sqrt(lambda);
        if (!std::isfinite(mode.frequency_hz)) {
            throw std::overflow_error("Maxwell cavity frequency overflow.");
        }
        mode.relative_residual = relative_residual;
        mode.edge_field.resize(matrices.edges.size(), 0.0);
        for (std::size_t i = 0; i < matrices.free_edges.size(); ++i) {
            mode.edge_field[matrices.free_edges[i]] = x[i];
        }
        result.modes.push_back(std::move(mode));
    }

    result.nullspace_dimension =
        result.gradient_nullspace_dimension + result.additional_zero_modes_detected;
    result.converged = projected.converged &&
        result.modes.size() == options.max_modes && residuals_converged;
    return result;
}

MaxwellCavityAudit3D audit_maxwell_cavity_modes_3d(
    const fem::TetrahedralMesh3D& mesh,const MaxwellCavityMatrices3D& matrices,
    std::span<const MaxwellCavityMode3D> modes,const MaxwellCavityAuditOptions3D& options){
    const auto tolerance=[](double x){return std::isfinite(x)&&x>0.&&x<1.;};
    if(modes.empty()||!tolerance(options.maximum_action_residual)||
       !tolerance(options.maximum_gradient_leakage)||!tolerance(options.maximum_curl_gradient_defect)||
       !tolerance(options.maximum_rayleigh_mismatch)||!tolerance(options.projection_relative_tolerance)||
       options.projection_iterations==0)
        throw std::invalid_argument("Invalid Maxwell cavity audit options.");
    mesh.validate();
    const auto edges=all_mesh_edges(mesh);
    const auto free=all_free_edges(mesh,edges);
    if(matrices.edges!=edges||matrices.free_edges!=free||
       matrices.stiffness.rows()!=free.size()||matrices.mass.rows()!=free.size())
        throw std::invalid_argument("Maxwell audit matrices do not match PEC topology.");
    validate_symmetric(matrices.stiffness,"Maxwell audit stiffness");
    validate_symmetric(matrices.mass,"Maxwell audit mass");
    const auto kd=matrices.stiffness.diagonal(),md=matrices.mass.diagonal();
    for(std::size_t i=0;i<kd.size();++i)if(kd[i]<0.||!(md[i]>0.)||!std::isfinite(kd[i])||!std::isfinite(md[i]))
        throw std::invalid_argument("Maxwell audit invalid diagonal.");
    const auto gradient=build_gradient(mesh,matrices);
    MaxwellCavityAudit3D out;
    out.gradient_dimension=gradient.potential_count;
    out.boundary_component_gradient_dimension=gradient.boundary_component_count;
    if(gradient.potential_count){
        // Each K row is composed with at most two endpoint incidences per
        // nonzero. Accumulate only touched scalar-potential entries.
        std::vector<std::vector<std::pair<std::size_t,double>>> g(free.size());
        gradient.incidence.for_each_nonzero([&](auto i,auto j,double x){g[i].emplace_back(j,x);});
        double kscale=0.;
        matrices.stiffness.for_each_nonzero([&](auto,auto,double x){kscale=std::max(kscale,std::abs(x));});
        if(!(kscale>0.))throw std::invalid_argument("Maxwell audit zero curl stiffness.");
        std::vector<long double> acc(gradient.potential_count);
        std::vector<bool> visited(gradient.potential_count);
        std::vector<std::size_t> touched;
        std::size_t row=0;
        long double knorm=0.,defect=0.;
        const auto flush=[&]{
            for(auto j:touched){defect=std::hypot(defect,acc[j]);acc[j]=0.;visited[j]=false;}
            touched.clear();
        };
        matrices.stiffness.for_each_nonzero([&](auto i,auto j,double value){
            if(i!=row){flush();row=i;}
            const auto v=static_cast<long double>(value)/kscale;
            knorm=std::hypot(knorm,v);
            for(auto [k,s]:g[j]){
                if(!visited[k]){visited[k]=true;touched.push_back(k);}
                acc[k]+=v*s;
            }
        });
        flush();
        out.relative_curl_gradient_defect=static_cast<double>(defect/(knorm*std::sqrt(static_cast<long double>(gradient.incidence.non_zeros()))));
    }
    out.passed=out.relative_curl_gradient_defect<=options.maximum_curl_gradient_defect;
    std::vector<bool> is_free(edges.size());
    for(auto i:free)is_free[i]=true;
    for(const auto& mode:modes){
        if(mode.edge_field.size()!=edges.size()||!(mode.vacuum_wavenumber_squared>0.)||!std::isfinite(mode.vacuum_wavenumber_squared))
            throw std::invalid_argument("Invalid Maxwell audit mode.");
        MaxwellCavityModeAudit3D a;a.exact_pec=true;
        double scale=0.;
        for(std::size_t i=0;i<edges.size();++i){
            const auto v=mode.edge_field[i];
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite Maxwell audit field.");
            if(!is_free[i]&&v!=0.)a.exact_pec=false;
            if(is_free[i])scale=std::max(scale,std::abs(v));
        }
        if(!(scale>0.))throw std::invalid_argument("Zero Maxwell audit free field.");
        std::vector<double> x; x.reserve(free.size());
        for(auto i:free)x.push_back(mode.edge_field[i]/scale);
        const auto mx=matrices.mass.multiply(x),kx=matrices.stiffness.multiply(x);
        const auto xn=mass_norm(x,mx);
        if(!(xn>0.))throw std::invalid_argument("Invalid Maxwell audit M norm.");
        const long double lambda=mode.vacuum_wavenumber_squared;
        long double rn=0.,kn=0.,mn=0.;
        for(std::size_t i=0;i<x.size();++i){
            rn=std::hypot(rn,static_cast<long double>(kx[i])-lambda*mx[i]);
            kn=std::hypot(kn,static_cast<long double>(kx[i]));
            mn=std::hypot(mn,lambda*mx[i]);
        }
        a.action_relative_residual=static_cast<double>(rn/(kn+mn));
        a.rayleigh_wavenumber_squared=dot(x,kx)/dot(x,mx);
        a.relative_rayleigh_mismatch=static_cast<double>(std::abs(static_cast<long double>(a.rayleigh_wavenumber_squared)-lambda)/lambda);
        a.projection_converged=true;
        if(gradient.potential_count){
            std::vector<double> rhs(gradient.potential_count);
            gradient.incidence.for_each_nonzero([&](auto i,auto j,double v){rhs[j]+=v*mx[i];});
            const auto bnorm=norm(rhs);
            if(bnorm>0.){
                // Scale right-hand side to avoid an absolute solve tolerance
                // masking an almost solenoidal mode.
                for(auto& v:rhs)v/=bnorm;
                linalg::SolverOptions solve{options.projection_iterations,options.projection_relative_tolerance,0.,linalg::PreconditionerType::Jacobi};
                const auto result=linalg::solve_conjugate_gradient(gradient.gram,rhs,solve);
                a.projection_iterations=result.iterations;
                auto residual=gradient.gram.multiply(result.solution);
                for(std::size_t i=0;i<rhs.size();++i)residual[i]-=rhs[i];
                a.projection_relative_residual=norm(residual)/norm(rhs);
                a.projection_converged=result.converged&&a.projection_relative_residual<=options.projection_relative_tolerance;
                auto corr=gradient.incidence.multiply(result.solution);
                for(auto& v:corr)v*=bnorm;
                a.gradient_mass_fraction=mass_norm(corr,matrices.mass.multiply(corr))/xn;
            }
        }
        a.passed=a.exact_pec&&a.projection_converged&&std::isfinite(a.action_relative_residual)&&
            a.action_relative_residual<=options.maximum_action_residual&&std::isfinite(a.gradient_mass_fraction)&&
            a.gradient_mass_fraction<=options.maximum_gradient_leakage&&std::isfinite(a.relative_rayleigh_mismatch)&&
            a.relative_rayleigh_mismatch<=options.maximum_rayleigh_mismatch;
        out.passed=out.passed&&a.passed;
        out.modes.push_back(a);
    }
    return out;
}

} // namespace toxal::physics
