#pragma once

#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"

#include <vector>

namespace toxal::physics {

// Experimental stationary ONE-WAY DC electrical -> thermal FEM coupling.
// -div(sigma grad(V)) = impressed current density [A/m^3].
// -div(k grad(T)) = q_base + grad(V) dot sigma grad(V).
// By default both physics use precisely the same tetrahedral mesh and ordering.
// There is no temperature-dependent electrical conductivity in this API.
struct Electrothermal3DProblem {
    fem::ScalarDiffusion3DProblem electrical; // sigma [S/m], V [V].
    fem::ScalarDiffusion3DProblem thermal;    // k [W/(m K)], T [K].

};

// Reusable DC electric conduction and P1 cellwise Joule dissipation.
// Does not solve any thermal problem or require thermal boundary anchoring.
struct DCJouleHeating3DResult {
    fem::ScalarDiffusion3DResult electrical_solution;
    std::vector<fem::Point3D> electric_field;
    std::vector<fem::Point3D> current_density;
    std::vector<double> joule_density;
    double total_joule_power_watts{};
};

[[nodiscard]] DCJouleHeating3DResult solve_dc_joule_heating_3d(
    const fem::ScalarDiffusion3DProblem& electrical,
    const linalg::SolverOptions& electrical_options = {}
);

struct Electrothermal3DResult {
    fem::ScalarDiffusion3DResult electrical_solution;
    std::vector<fem::Point3D> electric_field;  // -grad(V), [V/m].
    std::vector<fem::Point3D> current_density; // -sigma grad(V), [A/m^2].
    std::vector<double> joule_density;         // Cell-average E dot J [W/m^3].
    double total_joule_power_watts{};
    fem::ScalarDiffusion3DProblem heated_thermal_problem;
    fem::ScalarDiffusion3DResult thermal_solution;
    fem::DiffusionEnergyBalance3D thermal_balance;
    // For each thermal cell, index of its matching electrical cell. Electrical
    // field/current/Joule arrays retain electrical order; thermal sources and
    // solution retain thermal mesh order, including each input boundary load.
    std::vector<std::size_t> thermal_to_electrical_cell;
};

// Opt in to exact coordinate/connectivity matching for independently
// numbered versions of the same conforming tetrahedral mesh. No remeshing,
// coordinate tolerances, interpolation, or coincident distinct vertices.
// Only this stationary one-way entry point supports reordered meshes.
enum class ElectrothermalMeshMatch3D { IdenticalOrdering, ExactReordered };
[[nodiscard]] Electrothermal3DResult solve_one_way_electrothermal_3d(
    const Electrothermal3DProblem& problem,
    const linalg::SolverOptions& electrical_options = {},
    const linalg::SolverOptions& thermal_options = {},
    ElectrothermalMeshMatch3D mesh_match = ElectrothermalMeshMatch3D::IdenticalOrdering
);

} // namespace toxal::physics
