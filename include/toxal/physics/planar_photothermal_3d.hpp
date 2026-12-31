#pragma once

#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/physics/optical_helmholtz_power_audit.hpp"
#include "toxal/physics/planar_absorption_heat_3d.hpp"
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::physics {

enum class PlanarHeatProjection { CellAverage, ConsistentP1 };

struct PlanarPhotothermal3DProblem {
    fem::ScalarDiffusion3DProblem thermal;
    std::vector<double> optical_planes_m;
    std::vector<optics::Complex> relative_permittivity;
    double vacuum_wavelength_m{};
    double incident_index{1.0};
    double exit_index{1.0};
    double irradiance_W_m2{};
    double aperture_m2{};
    PlanarHeatProjection projection{PlanarHeatProjection::CellAverage};
};

struct PlanarPhotothermal3DResult {
    optics::Helmholtz1DResult optical;
    optics::HelmholtzPowerAudit optical_power_audit;
    PlanarAbsorptionHeat3D deposited_heat;
    fem::ScalarDiffusion3DResult thermal;
    fem::DiffusionEnergyBalance3D thermal_power_audit;
};

// Steady one-way, normal-incidence coupling. Optical slabs and tetrahedra do
// not need matching z coordinates. The mesh must partition a constant aperture;
// the default is a conservative thermal cell average. ConsistentP1 instead
// applies integrated cut-cell nodal loads. For either mode, optical
// deposition is additive to both pre-existing thermal source types. The
// returned thermal energy ledger includes all sources, not just optical heat.
// Rejects invalid inputs, unresolved optical balance and thermal nonconvergence.
[[nodiscard]] PlanarPhotothermal3DResult solve_planar_photothermal_3d(
    const PlanarPhotothermal3DProblem& problem,
    const linalg::SolverOptions& thermal_options = {});

struct PlanarThermoOptic3DOptions {
    double reference_temperature_K{300.0};
    double relaxation{0.7};
    double temperature_tolerance_K{1e-6};
    double permittivity_tolerance{1e-8};
    std::size_t max_iterations{40};
    // Opt-in: reuse immutable exact cut-cell geometry across Picard iterations.
    bool reuse_transfer_geometry{false};
};

struct PlanarThermoOptic3DResult {
    PlanarPhotothermal3DResult fields;
    std::vector<optics::Complex> permittivity_used;
    std::vector<double> slab_temperature_used_K;
    std::vector<double> slab_temperature_solved_K;
    double max_temperature_defect_K{};
    double max_permittivity_defect{};
    std::size_t iterations{};
    bool converged{};
};

// Steady, normal-incidence two-way coupling. Per slab, use the volume-mean
// P1 thermal field and epsilon(T)=epsilon_ref+d_epsilon_d_K*(T-T_ref).
// Picard convergence checks both unrelaxed defects. Iteration exhaustion
// returns the last consistent optical/thermal solve pair with converged=false;
// invalid material (including gain) and failed inner solves still throw.
[[nodiscard]] PlanarThermoOptic3DResult solve_planar_thermo_optic_3d(
    const PlanarPhotothermal3DProblem& problem,
    std::span<const optics::Complex> d_epsilon_d_K,
    const PlanarThermoOptic3DOptions& options = {},
    const linalg::SolverOptions& thermal_options = {});

} // namespace toxal::physics
