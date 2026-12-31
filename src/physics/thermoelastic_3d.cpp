#include "toxal/physics/thermoelastic_3d.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::physics {

Thermoelastic3DResult solve_one_way_thermoelastic_3d(
    const Thermoelastic3DProblem& problem,
    const linalg::SolverOptions& thermal_options,
    const linalg::SolverOptions& mechanical_options) {
    const auto& tmesh = problem.thermal.mesh;
    const auto& m = problem.mechanical;
    if (tmesh.nodes.size() != m.mesh.nodes.size() ||
        tmesh.elements != m.mesh.elements) {
        throw std::invalid_argument("Thermoelastic 3D requires identical mesh ordering.");
    }
    for (std::size_t i = 0; i < tmesh.nodes.size(); ++i) {
        const auto& a = tmesh.nodes[i];
        const auto& b = m.mesh.nodes[i];
        if (a.x != b.x || a.y != b.y || a.z != b.z) {
            throw std::invalid_argument("Thermoelastic 3D requires identical mesh coordinates.");
        }
    }
    const auto cells = tmesh.elements.size();
    if (!m.cell_temperature_change_kelvin.empty() ||
        m.cell_materials.size() != cells ||
        m.cell_thermal_expansion_per_kelvin.size() != cells ||
        problem.cell_reference_temperature_kelvin.size() != cells) {
        throw std::invalid_argument("Thermoelastic 3D requires complete cellwise materials/references and no prescribed temperature changes.");
    }
    for (std::size_t e = 0; e < cells; ++e) {
        if (!std::isfinite(m.cell_thermal_expansion_per_kelvin[e]) ||
            !std::isfinite(problem.cell_reference_temperature_kelvin[e])) {
            throw std::invalid_argument("Thermoelastic 3D requires finite alpha and reference temperature.");
        }
    }
    auto thermal = problem.thermal;
    // A compatible pure-Neumann solve has an arbitrary additive gauge;
    // transferring that gauge into eigenstrain would invent mechanical load.
    thermal.require_anchored_components = true;
    Thermoelastic3DResult result;
    result.thermal_solution = fem::solve_scalar_diffusion_3d(thermal, thermal_options);
    if (!result.thermal_solution.linear_solver.converged) {
        throw std::runtime_error("Thermoelastic 3D thermal solve did not converge.");
    }
    result.thermal_balance = fem::evaluate_diffusion_energy_balance_3d(
        thermal, result.thermal_solution.values);
    result.cell_temperature_change_kelvin.reserve(cells);
    for (std::size_t e = 0; e < cells; ++e) {
        // Subtract reference before averaging, using extended precision;
        // P1 shape functions each integrate to volume / 4.
        const long double reference = problem.cell_reference_temperature_kelvin[e];
        long double difference = 0.0L;
        for (const auto node : tmesh.elements[e]) {
            difference += (static_cast<long double>(result.thermal_solution.values[node]) -
                           reference) / 4.0L;
        }
        if (!std::isfinite(difference) ||
            std::abs(difference) > static_cast<long double>(std::numeric_limits<double>::max())) {
            throw std::overflow_error("Thermoelastic 3D projected temperature exceeds double range.");
        }
        result.cell_temperature_change_kelvin.push_back(static_cast<double>(difference));
    }
    auto mechanical = m;
    mechanical.cell_temperature_change_kelvin = result.cell_temperature_change_kelvin;
    result.mechanical_solution = solve_linear_elasticity_3d(mechanical, mechanical_options);
    if (!result.mechanical_solution.linear_solver.converged) {
        throw std::runtime_error("Thermoelastic 3D mechanical solve did not converge.");
    }
    return result;
}

} // namespace toxal::physics
