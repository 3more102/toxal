#include "toxal/physics/electrothermal_3d.hpp"

#include "toxal/fem/p1_flux_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {

void require_same_mesh(const fem::TetrahedralMesh3D& a,
                       const fem::TetrahedralMesh3D& b) {
    if (a.nodes.size() != b.nodes.size() ||
        a.elements.size() != b.elements.size()) {
        throw std::invalid_argument(
            "Electrothermal 3D requires identical electrical and thermal meshes.");
    }
    for (std::size_t i = 0; i < a.nodes.size(); ++i) {
        if (a.nodes[i].x != b.nodes[i].x ||
            a.nodes[i].y != b.nodes[i].y ||
            a.nodes[i].z != b.nodes[i].z) {
            throw std::invalid_argument(
                "Electrothermal 3D meshes have different coordinates.");
        }
    }
    for (std::size_t i = 0; i < a.elements.size(); ++i) {
        if (a.elements[i] != b.elements[i]) {
            throw std::invalid_argument(
                "Electrothermal 3D meshes have different element ordering.");
        }
    }
}

// Exact mesh correspondence: sorted coordinates and unordered tetrahedral
// vertex sets. Validate before any physics callback or partial transfer.
[[nodiscard]] std::vector<std::size_t> match_reordered_mesh(
    const fem::TetrahedralMesh3D& a, const fem::TetrahedralMesh3D& b) {
    if (a.nodes.size() != b.nodes.size() ||
        a.elements.size() != b.elements.size()) {
        throw std::invalid_argument(
            "Electrothermal 3D reordered meshes must have equal counts.");
    }
    a.validate();
    b.validate();
    using PointKey = std::array<double, 3>;
    std::map<PointKey, std::size_t> coordinates;
    for (std::size_t i = 0; i < a.nodes.size(); ++i) {
        const auto& p = a.nodes[i];
        if (!coordinates.emplace(PointKey{p.x,p.y,p.z}, i).second)
            throw std::invalid_argument("Electrothermal 3D ambiguous electrical vertex.");
    }
    std::vector<std::size_t> node_map(b.nodes.size());
    std::vector<bool> used_nodes(a.nodes.size(), false);
    for (std::size_t i = 0; i < b.nodes.size(); ++i) {
        const auto& p = b.nodes[i];
        const auto found = coordinates.find(PointKey{p.x,p.y,p.z});
        if (found == coordinates.end() || used_nodes[found->second])
            throw std::invalid_argument("Electrothermal 3D no unique exact thermal vertex match.");
        node_map[i] = found->second;
        used_nodes[found->second] = true;
    }
    std::map<fem::Tetrahedron3D, std::size_t> cells;
    for (std::size_t i = 0; i < a.elements.size(); ++i) {
        auto key = a.elements[i];
        std::sort(key.begin(), key.end());
        if (!cells.emplace(key, i).second)
            throw std::invalid_argument("Electrothermal 3D ambiguous electrical cell.");
    }
    std::vector<std::size_t> cell_map(b.elements.size());
    for (std::size_t i = 0; i < b.elements.size(); ++i) {
        auto key = b.elements[i];
        for (auto& n : key) n = node_map[n];
        std::sort(key.begin(), key.end());
        const auto found = cells.find(key);
        if (found == cells.end())
            throw std::invalid_argument("Electrothermal 3D no unique exact thermal cell match.");
        cell_map[i] = found->second;
        cells.erase(found);
    }
    return cell_map;
}

[[nodiscard]] double checked_double(const long double value, const char* message) {
    if (!std::isfinite(value) ||
        value > static_cast<long double>(std::numeric_limits<double>::max()) ||
        value < -static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error(message);
    }
    return static_cast<double>(value);
}

} // namespace

DCJouleHeating3DResult solve_dc_joule_heating_3d(
    const fem::ScalarDiffusion3DProblem& electrical,
    const linalg::SolverOptions& electrical_options
) {
    DCJouleHeating3DResult result;
    result.electrical_solution =
        fem::solve_scalar_diffusion_3d(electrical, electrical_options);
    if (!result.electrical_solution.linear_solver.converged) {
        throw std::runtime_error("Electrothermal 3D electrical solve did not converge.");
    }
    // Flux averages use precisely the conductivity selection and quadrature
    // of the stationary P1 electrical stiffness assembly, scalar or SPD tensor.
    const auto fluxes = fem::evaluate_p1_tetrahedral_flux_3d(
        electrical, result.electrical_solution.values);
    result.electric_field.reserve(fluxes.size());
    result.current_density.reserve(fluxes.size());
    result.joule_density.reserve(fluxes.size());

    long double integrated_power = 0.0L;
    for (std::size_t element = 0; element < fluxes.size(); ++element) {
        const auto& flux = fluxes[element];
        const fem::Point3D field{
            -flux.gradient.x, -flux.gradient.y, -flux.gradient.z
        };
        const long double x = static_cast<long double>(field.x) * flux.flux.x;
        const long double y = static_cast<long double>(field.y) * flux.flux.y;
        const long double z = static_cast<long double>(field.z) * flux.flux.z;
        const long double power_density = x + y + z;
        const long double scale = std::abs(x) + std::abs(y) + std::abs(z);
        // Positive-definite conductivity guarantees nonnegative dissipation.
        // Tolerate only last-bit cancellation for off-diagonal tensors.
        if (!std::isfinite(power_density) ||
            power_density < -256.0L *
                std::numeric_limits<long double>::epsilon() * scale) {
            throw std::overflow_error(
                "Electrothermal 3D Joule density is non-finite or negative.");
        }
        const long double nonnegative = std::max(0.0L, power_density);
        const double density = checked_double(
            nonnegative, "Electrothermal 3D Joule density exceeds double range.");
        const auto basis = fem::evaluate_tetrahedron_p1_physical_gradients_3d(
            electrical.mesh, element);
        const long double volume =
            std::abs(static_cast<long double>(basis.signed_jacobian_determinant))
            / 6.0L;
        integrated_power += volume * nonnegative;
        result.electric_field.push_back(field);
        result.current_density.push_back(flux.flux);
        result.joule_density.push_back(density);
    }
    result.total_joule_power_watts = checked_double(
        integrated_power, "Electrothermal 3D total Joule power overflows.");

    return result;
}

Electrothermal3DResult solve_one_way_electrothermal_3d(
    const Electrothermal3DProblem& problem,
    const linalg::SolverOptions& electrical_options,
    const linalg::SolverOptions& thermal_options,
    ElectrothermalMeshMatch3D mesh_match
) {
    std::vector<std::size_t> cell_map;
    if (mesh_match == ElectrothermalMeshMatch3D::ExactReordered) {
        cell_map = match_reordered_mesh(problem.electrical.mesh, problem.thermal.mesh);
    } else if (mesh_match == ElectrothermalMeshMatch3D::IdenticalOrdering) {
        require_same_mesh(problem.electrical.mesh, problem.thermal.mesh);
        cell_map.resize(problem.thermal.mesh.elements.size());
        std::iota(cell_map.begin(), cell_map.end(), std::size_t{0});
    } else {
        throw std::invalid_argument("Electrothermal 3D unknown mesh matching mode.");
    }
    auto joule = solve_dc_joule_heating_3d(problem.electrical, electrical_options);
    Electrothermal3DResult result;
    result.electrical_solution = std::move(joule.electrical_solution);
    result.electric_field = std::move(joule.electric_field);
    result.current_density = std::move(joule.current_density);
    result.joule_density = std::move(joule.joule_density);
    result.total_joule_power_watts = joule.total_joule_power_watts;
    result.heated_thermal_problem = problem.thermal;
    result.thermal_to_electrical_cell = std::move(cell_map);
    auto& sources = result.heated_thermal_problem.cell_source;
    if (!sources.empty() && sources.size() != result.joule_density.size()) {
        throw std::invalid_argument(
            "Electrothermal 3D thermal cell source count must equal cell count.");
    }
    if (sources.empty()) sources.assign(result.joule_density.size(), 0.0);
    for (std::size_t i = 0; i < sources.size(); ++i) {
        if (!std::isfinite(sources[i])) {
            throw std::invalid_argument(
                "Electrothermal 3D base thermal cell sources must be finite.");
        }
        sources[i] = checked_double(
            static_cast<long double>(sources[i]) +
            static_cast<long double>(result.joule_density[result.thermal_to_electrical_cell[i]]),
            "Electrothermal 3D combined thermal source overflows.");
    }

    result.thermal_solution = fem::solve_scalar_diffusion_3d(
        result.heated_thermal_problem, thermal_options);
    if (!result.thermal_solution.linear_solver.converged) {
        throw std::runtime_error("Electrothermal 3D thermal solve did not converge.");
    }
    result.thermal_balance = fem::evaluate_diffusion_energy_balance_3d(
        result.heated_thermal_problem, result.thermal_solution.values);
    return result;
}

} // namespace toxal::physics
