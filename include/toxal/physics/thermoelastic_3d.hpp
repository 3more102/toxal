#pragma once

#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/physics/linear_elasticity_3d.hpp"

namespace toxal::physics {

// Stationary one-way temperature -> isotropic small-strain elasticity.
// Both problems must describe the identical tetrahedral mesh AND ordering.
// Thermal conductivity and elastic properties are independent per-cell
// material definitions. For each cell, stress-free temperature is in kelvin.
struct Thermoelastic3DProblem {
    fem::ScalarDiffusion3DProblem thermal;
    LinearElasticity3DProblem mechanical;
    // Exactly one finite reference temperature per tetrahedron. Existing
    // mechanical.cell_thermal_expansion_per_kelvin defines alpha per cell.
    // mechanical.cell_temperature_change_kelvin must be empty: the coupled
    // solve owns that field and never overrides prescribed temperature data.
    std::vector<double> cell_reference_temperature_kelvin;
};

struct Thermoelastic3DResult {
    fem::ScalarDiffusion3DResult thermal_solution;
    fem::DiffusionEnergyBalance3D thermal_balance;
    // Exact P1 cell-average temperature difference from the stress-free
    // reference. This is the consistent load projection for constant alpha
    // and elastic material per tetrahedron, not a pointwise stress field.
    std::vector<double> cell_temperature_change_kelvin;
    LinearElasticity3DResult mechanical_solution;
};

// Refuses floating thermal reference components or unconverged subsolves.
// Mechanical deformation does not update mesh, conductivity, or heat loads;
// no contact, buckling, transient heat, or nonlinear material coupling.
[[nodiscard]] Thermoelastic3DResult solve_one_way_thermoelastic_3d(
    const Thermoelastic3DProblem& problem,
    const linalg::SolverOptions& thermal_options = {},
    const linalg::SolverOptions& mechanical_options = {});

} // namespace toxal::physics
