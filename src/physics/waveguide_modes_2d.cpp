#include "toxal/physics/waveguide_modes_2d.hpp"

#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <initializer_list>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::physics {
namespace {

using EdgeKey = std::pair<std::size_t, std::size_t>;

[[nodiscard]] std::vector<bool> exterior_vertex_mask(const fem::TriangleMesh2D& mesh) {
    std::map<EdgeKey, std::size_t> incidence;
    for (const auto& element : mesh.elements) {
        for (std::size_t local = 0; local < 3; ++local) {
            auto first = element[local];
            auto second = element[(local + 1U) % 3U];
            if (first > second) std::swap(first, second);
            ++incidence[{first, second}];
        }
    }

    std::vector<bool> boundary(mesh.nodes.size(), false);
    for (const auto& [edge, count] : incidence) {
        if (count == 1U) {
            boundary[edge.first] = true;
            boundary[edge.second] = true;
        } else if (count != 2U) {
            throw std::invalid_argument("Invalid triangle-edge incidence in waveguide mesh.");
        }
    }
    return boundary;
}

[[nodiscard]] bool positive_finite(const double value) {
    return std::isfinite(value) && value > 0.0;
}

} // namespace

WaveguideModesResult2D solve_waveguide_modes_2d(
    const WaveguideModeProblem2D& problem,
    const std::size_t max_modes,
    const linalg::SparseSymmetricEigenOptions& eigen_options) {
    if (max_modes == 0U) {
        throw std::invalid_argument("At least one waveguide mode must be requested.");
    }
    if (eigen_options.max_subspace == 0U || eigen_options.max_subspace > 512U ||
        eigen_options.max_mass_iterations == 0U ||
        !positive_finite(eigen_options.relative_tolerance) ||
        eigen_options.relative_tolerance >= 1.0 ||
        !positive_finite(eigen_options.mass_solve_relative_tolerance) ||
        eigen_options.mass_solve_relative_tolerance >= 1.0 ||
        !positive_finite(eigen_options.breakdown_tolerance) ||
        eigen_options.breakdown_tolerance >= 1.0) {
        throw std::invalid_argument("Invalid waveguide sparse generalized-eigensolver options.");
    }
    problem.mesh.validate();
    if (problem.materials.size() != problem.mesh.elements.size()) {
        throw std::invalid_argument("Waveguide material count must match triangle count.");
    }
    if (!positive_finite(problem.vacuum_wavelength_m) ||
        !positive_finite(problem.cladding_index)) {
        throw std::invalid_argument("Wavelength and cladding index must be finite and positive.");
    }
    if (problem.polarization != WaveguidePolarization2D::TE_Ez &&
        problem.polarization != WaveguidePolarization2D::TM_Hz) {
        throw std::invalid_argument("Unsupported scalar waveguide polarization.");
    }

    constexpr double pi = std::numbers::pi_v<double>;
    const double k0 = 2.0 * pi / problem.vacuum_wavelength_m;
    const double k0_squared = k0 * k0;
    if (!positive_finite(k0) || !positive_finite(k0_squared)) {
        throw std::overflow_error("Vacuum wavenumber exceeds the supported numeric range.");
    }

    const double cladding_squared = problem.cladding_index * problem.cladding_index;
    if (!positive_finite(cladding_squared)) {
        throw std::overflow_error("Cladding light-line index exceeds supported numeric range.");
    }
    double maximum_material_index = 0.0;
    double maximum_light_line_gap = 0.0;
    for (const auto& material : problem.materials) {
        if (!positive_finite(material.relative_permittivity) ||
            !positive_finite(material.relative_permeability)) {
            throw std::invalid_argument(
                "Waveguide materials must have finite positive real permittivity and permeability.");
        }
        const double index = std::sqrt(material.relative_permittivity) *
                             std::sqrt(material.relative_permeability);
        if (!positive_finite(index)) {
            throw std::overflow_error("Waveguide material index exceeds the supported numeric range.");
        }
        maximum_material_index = std::max(maximum_material_index, index);
        const double gap = std::fma(material.relative_permittivity,
                                    material.relative_permeability, -cladding_squared);
        if (!std::isfinite(gap)) {
            throw std::overflow_error("Waveguide material light-line difference overflow.");
        }
        maximum_light_line_gap = std::max(maximum_light_line_gap, gap);
    }
    const double index_scale = std::max({1.0, problem.cladding_index, maximum_material_index});
    const double index_tolerance =
        64.0 * std::numeric_limits<double>::epsilon() * index_scale;
    if (problem.cladding_index > maximum_material_index + index_tolerance) {
        throw std::invalid_argument("Cladding index cannot exceed the maximum material index.");
    }

    const auto boundary = exterior_vertex_mask(problem.mesh);
    std::vector<bool> constrained(problem.mesh.nodes.size(), false);
    if (problem.dirichlet_boundary_nodes.empty()) {
        constrained = boundary;
    } else {
        for (const std::size_t node : problem.dirichlet_boundary_nodes) {
            if (node >= problem.mesh.nodes.size()) {
                throw std::out_of_range("Waveguide Dirichlet node is outside the mesh.");
            }
            if (!boundary[node]) {
                throw std::invalid_argument("Waveguide Dirichlet constraints must lie on the exterior boundary.");
            }
            if (constrained[node]) {
                throw std::invalid_argument("Duplicate waveguide Dirichlet node.");
            }
            constrained[node] = true;
        }
    }

    constexpr std::size_t invalid_index = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> free_index(problem.mesh.nodes.size(), invalid_index);
    std::size_t free_count = 0;
    WaveguideModesResult2D result;
    for (std::size_t node = 0; node < problem.mesh.nodes.size(); ++node) {
        if (constrained[node]) {
            ++result.constrained_nodes;
        } else {
            free_index[node] = free_count++;
        }
    }
    result.free_nodes = free_count;
    if (free_count == 0U) {
        throw std::invalid_argument("Waveguide constraints leave no free scalar degrees of freedom.");
    }

    // No material contrast above the declared cladding means no bound modes.
    if (maximum_material_index <= problem.cladding_index + index_tolerance) {
        result.converged = true;
        return result;
    }

    if (problem.mesh.elements.size() >
        std::numeric_limits<std::size_t>::max() / 9U) {
        throw std::length_error("Waveguide element count exceeds sparse assembly limits.");
    }
    std::vector<linalg::Triplet> operator_entries;
    std::vector<linalg::Triplet> mass_entries;
    std::vector<double> element_areas;
    std::vector<double> element_mass_coefficients;
    operator_entries.reserve(problem.mesh.elements.size() * 9U);
    mass_entries.reserve(problem.mesh.elements.size() * 9U);
    element_areas.reserve(problem.mesh.elements.size());
    element_mass_coefficients.reserve(problem.mesh.elements.size());

    for (std::size_t element_index = 0;
         element_index < problem.mesh.elements.size(); ++element_index) {
        const auto& element = problem.mesh.elements[element_index];
        const auto& p0 = problem.mesh.nodes[element[0]];
        const auto& p1 = problem.mesh.nodes[element[1]];
        const auto& p2 = problem.mesh.nodes[element[2]];
        // Work with local k0-scaled offsets, rather than SI gradients or
        // absolute dimensioned coordinates. The generalized spectrum is
        // n_eff^2 - n_clad^2, not beta^2, avoiding a large common light line.
        const double x1 = k0 * (p1.x-p0.x);
        const double y1 = k0 * (p1.y-p0.y);
        const double x2 = k0 * (p2.x-p0.x);
        const double y2 = k0 * (p2.y-p0.y);
        const double determinant = x1*y2-x2*y1;
        const double area = 0.5 * std::abs(determinant);
        if (!positive_finite(area) || !std::isfinite(determinant)) {
            throw std::invalid_argument("Invalid normalized triangle geometry in waveguide assembly.");
        }
        const std::array<std::array<double, 2>, 3> gradients{{
            {{(y1-y2)/determinant, (x2-x1)/determinant}},
            {{y2/determinant, -x2/determinant}},
            {{-y1/determinant, x1/determinant}}
        }};

        const auto& material = problem.materials[element_index];
        double gradient_coefficient = 0.0;
        double mass_coefficient = 0.0;
        if (problem.polarization == WaveguidePolarization2D::TE_Ez) {
            gradient_coefficient = 1.0 / material.relative_permeability;
            mass_coefficient = 1.0 / material.relative_permeability;
        } else {
            gradient_coefficient = 1.0 / material.relative_permittivity;
            mass_coefficient = 1.0 / material.relative_permittivity;
        }

        if (!positive_finite(gradient_coefficient) ||
            !positive_finite(mass_coefficient)) {
            throw std::overflow_error("Waveguide material weighting exceeds the supported numeric range.");
        }
        const double mass_scale = area / 12.0;
        const double material_gap = std::fma(material.relative_permittivity,
                                             material.relative_permeability, -cladding_squared);
        const double potential_scale = material_gap * mass_coefficient * mass_scale;
        const double gradient_scale = area * gradient_coefficient;
        const double weighted_mass_scale = mass_coefficient * mass_scale;
        if (!positive_finite(mass_scale) || !std::isfinite(potential_scale) ||
            !positive_finite(gradient_scale) || !positive_finite(weighted_mass_scale)) {
            throw std::overflow_error("Waveguide element coefficient overflow.");
        }
        element_areas.push_back(area);
        element_mass_coefficients.push_back(mass_coefficient);

        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                const double gradient_dot =
                    gradients[i][0] * gradients[j][0] +
                    gradients[i][1] * gradients[j][1];
                const double shape_mass = (i == j ? 2.0 : 1.0);
                const double local_operator =
                    potential_scale * shape_mass - gradient_scale * gradient_dot;
                const double local_mass = weighted_mass_scale * shape_mass;
                if (!std::isfinite(local_operator) || !std::isfinite(local_mass)) {
                    throw std::overflow_error("Waveguide local matrix entry overflow.");
                }

                const std::size_t row = free_index[element[i]];
                const std::size_t column = free_index[element[j]];
                if (row != invalid_index && column != invalid_index) {
                    operator_entries.push_back({row, column, local_operator});
                    mass_entries.push_back({row, column, local_mass});
                }
            }
        }
    }

    const auto wave_operator = linalg::CsrMatrix::from_triplets(
        free_count, free_count, operator_entries);
    const auto mass = linalg::CsrMatrix::from_triplets(
        free_count, free_count, mass_entries);
    auto sparse_options = eigen_options;
    sparse_options.max_modes = max_modes;
    const auto eigen = linalg::solve_sparse_symmetric_generalized_eigen(
        wave_operator, mass, sparse_options);

    result.subspace_dimension = eigen.subspace_dimension;
    result.mass_solve_iterations = eigen.mass_solve_iterations;
    result.converged = eigen.converged;

    const double maximum_squared = maximum_material_index*maximum_material_index;
    if (!positive_finite(maximum_squared)) {
        throw std::overflow_error("Waveguide index bound overflow.");
    }
    // Material contrast and rounding determine the light-line margin,
    // rather than an unrelated fixed multiple of the iterative tolerance.
    const double roundoff_margin =
        128.0 * std::numeric_limits<double>::epsilon() *
        std::max({1.0,cladding_squared,maximum_squared});
    const auto mass_diagonal = mass.diagonal();

    for (auto it = eigen.eigenpairs.begin();
         it != eigen.eigenpairs.end() && result.modes.size() < max_modes; ++it) {
        const double gap = it->eigenvalue;
        if (!std::isfinite(gap)) {
            throw std::runtime_error("Waveguide eigensolver returned a nonfinite eigenvalue.");
        }
        const auto Ax = wave_operator.multiply(it->eigenvector);
        const auto Mx = mass.multiply(it->eigenvector);
        // For a consistent scalar P1 triangle mass matrix, M >= D/2
        // where D is its diagonal. The property is preserved by assembly
        // and by removing constrained rows/columns. Therefore a normalized
        // Ritz vector has eigenvalue residual bound
        // ||r||_(M^-1) <= sqrt(2 sum_i r_i^2 / D_ii).
        // This bounds distance to a discrete eigenvalue, not spectral order
        // or error to the continuous/open waveguide problem.
        double residual_bound = 0.0;
        for (std::size_t i=0;i<Ax.size();++i) {
            const double r = std::fma(-gap,Mx[i],Ax[i]);
            residual_bound = std::hypot(residual_bound,
                std::sqrt(2.0)*r/std::sqrt(mass_diagonal[i]));
        }
        if (!std::isfinite(residual_bound)) {
            throw std::runtime_error("Waveguide light-line residual bound is nonfinite.");
        }
        const double uncertainty = residual_bound + roundoff_margin;
        if (gap <= uncertainty) {
            if (gap + uncertainty >= 0.0) {
                ++result.unresolved_light_line_candidates;
                result.converged = false;
            }
            continue;
        }
        if (gap > maximum_light_line_gap + uncertainty) {
            throw std::runtime_error("Waveguide eigenvalue exceeds the maximum material light line.");
        }
        if (gap >= maximum_light_line_gap - uncertainty) {
            ++result.unresolved_light_line_candidates;
            result.converged = false;
            continue;
        }

        const double effective_index = std::sqrt(cladding_squared+gap);
        const double beta = k0*effective_index;
        const double beta_squared = beta*beta;
        if (!positive_finite(beta) || !positive_finite(beta_squared)) {
            throw std::overflow_error("Waveguide propagation constant exceeds supported numeric range.");
        }
        if (!(effective_index > problem.cladding_index &&
              effective_index < maximum_material_index)) {
            ++result.unresolved_light_line_candidates;
            result.converged = false;
            continue;
        }

        WaveguideMode2D mode;
        mode.effective_index = effective_index;
        mode.propagation_constant_per_m = beta;
        mode.propagation_constant_squared_per_m2 = beta_squared;
        mode.relative_residual = it->relative_residual;
        mode.light_line_index_squared_gap = gap;
        mode.light_line_gap_residual_bound = residual_bound;
        mode.scalar_field.assign(problem.mesh.nodes.size(), 0.0);
        for (std::size_t node = 0; node < problem.mesh.nodes.size(); ++node) {
            if (free_index[node] != invalid_index) {
                // M_scaled = k0^2 M_SI, so multiplying by k0 restores
                // the existing physical modal mass normalization.
                mode.scalar_field[node] = k0*it->eigenvector[free_index[node]];
                if (!std::isfinite(mode.scalar_field[node])) {
                    throw std::overflow_error("Waveguide SI modal field overflow.");
                }
            }
        }

        const auto largest = std::max_element(
            mode.scalar_field.begin(), mode.scalar_field.end(),
            [](const double lhs, const double rhs) {
                return std::abs(lhs) < std::abs(rhs);
            });
        if (largest != mode.scalar_field.end() && *largest < 0.0) {
            for (double& value : mode.scalar_field) value = -value;
        }

        double total_weighted_norm = 0.0;
        double core_weighted_norm = 0.0;
        for (std::size_t element_index = 0;
             element_index < problem.mesh.elements.size(); ++element_index) {
            const auto& element = problem.mesh.elements[element_index];
            const double u0 = mode.scalar_field[element[0]]/k0;
            const double u1 = mode.scalar_field[element[1]]/k0;
            const double u2 = mode.scalar_field[element[2]]/k0;
            const double field_sum = u0 + u1 + u2;
            const double quadratic_sum =
                u0 * u0 + u1 * u1 + u2 * u2 + field_sum * field_sum;
            const double weighted_integral =
                element_mass_coefficients[element_index] *
                element_areas[element_index] / 12.0 * quadratic_sum;
            if (!std::isfinite(weighted_integral) || weighted_integral < 0.0) {
                throw std::runtime_error("Invalid waveguide modal mass integral.");
            }
            total_weighted_norm += weighted_integral;
            const auto& material = problem.materials[element_index];
            const double material_index =
                std::sqrt(material.relative_permittivity) *
                std::sqrt(material.relative_permeability);
            if (material_index > problem.cladding_index + index_tolerance) {
                core_weighted_norm += weighted_integral;
            }
        }
        if (!positive_finite(total_weighted_norm) ||
            !std::isfinite(core_weighted_norm)) {
            throw std::runtime_error("Invalid waveguide modal normalization integral.");
        }
        mode.core_confinement_factor = std::clamp(
            core_weighted_norm / total_weighted_norm, 0.0, 1.0);
        result.modes.push_back(std::move(mode));
    }
    return result;
}

} // namespace toxal::physics
