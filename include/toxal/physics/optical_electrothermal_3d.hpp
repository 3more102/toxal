#pragma once
#include "toxal/physics/cartesian_tetra_heat_3d.hpp"
#include "toxal/physics/electrothermal_3d.hpp"

namespace toxal::physics {
// Passive planar optical absorption, source-free DC voltage-driven
// conduction, and stationary heat on the identical electrical/thermal
// tetrahedral mesh. Optical source uses a nonmatching Cartesian
// intermediate partition and exact consistent P1 deposition.
struct OpticalElectrothermal3DProblem {
    fem::ScalarDiffusion3DProblem electrical;
    fem::ScalarDiffusion3DProblem thermal;
    fvm::CartesianCellFaces3D optical_heat_cells;
    std::vector<double> optical_planes_m;
    std::vector<optics::Complex> optical_relative_permittivity;
    PlanarIllumination illumination;
    // Optional per-cell relative slope: sigma(T)=sigma_ref*(1+beta*(T_cell-T_ref)).
    // Empty or all zero means strictly one-way optical + DC heating.
    std::vector<double> conductivity_relative_slope_per_K;
    double reference_temperature_K{300.};
};
struct OpticalElectrothermal3DOptions {
    double relaxation{.7};
    double temperature_tolerance_K{1e-6};
    double conductivity_relative_tolerance{1e-8};
    // Both factors are relative to the specified reference conductivity.
    double minimum_conductivity_factor{.2},maximum_conductivity_factor{5.};
    std::size_t max_iterations{50};
    double audit_relative_tolerance{1e-6};
    double audit_absolute_current_A{1e-12};
    double audit_absolute_power_W{1e-14};
};
// Weak reactions at explicit electrical Dirichlet nodes, not individually
// resolved physical face fluxes. Positive current means out of the solid.
struct OpticalElectrothermal3DTerminal {
    std::size_t node{};
    double voltage_V{},outward_current_A{},input_power_W{};
};
struct OpticalElectrothermal3DLedger {
    std::vector<OpticalElectrothermal3DTerminal> terminals;
    double total_terminal_outward_current_A{},sum_abs_terminal_current_A{};
    double max_free_current_residual_A{},terminal_input_power_W{};
    double joule_power_W{},terminal_minus_joule_W{};
    double optical_absorbed_W{},optical_deposited_W{},base_generated_W{};
    double expected_generated_W{},thermal_generated_W{},source_partition_defect_W{};
    fem::DiffusionEnergyBalance3D thermal_balance;
};
struct OpticalElectrothermal3DIteration {
    std::size_t iteration{};
    double max_temperature_defect_K{},max_relative_conductivity_defect{};
    double joule_power_W{},optical_deposited_W{},thermal_balance_defect_W{};
};
enum class OpticalElectrothermal3DStatus { Converged,IterationLimit,ConductivityBound };
struct OpticalElectrothermal3DResult {
    CartesianOpticalTetraHeat3D optical;
    DCJouleHeating3DResult dc;
    fem::ScalarDiffusion3DResult thermal;
    std::vector<double> conductivity_used_S_m;
    std::vector<double> temperature_used_K;
    OpticalElectrothermal3DLedger ledger;
    std::vector<OpticalElectrothermal3DIteration> history;
    OpticalElectrothermal3DStatus status{};
    [[nodiscard]] bool converged()const noexcept{return status==OpticalElectrothermal3DStatus::Converged;}
};
// Electrical: positive isotropic cell conductivity, explicit nodal Dirichlet
// only, no impressed sources/face loads. Thermal: cellwise isotropic
// conductivity, optional signed base cell source, physically anchored
// boundary conditions. Optical properties are fixed (no optical feedback).
// Every returned field set uses the same exact optical deposition and one
// consistent DC/heat stage. On feedback iteration cap/bound returns last
// consistent stage with nonconverged status; invalid initial material,
// unanchored domains, failed linear solves/audits throw.
[[nodiscard]] OpticalElectrothermal3DResult solve_optical_electrothermal_3d(
    const OpticalElectrothermal3DProblem&,const OpticalElectrothermal3DOptions& options={},
    const linalg::SolverOptions& electrical_options={},const linalg::SolverOptions& thermal_options={});
} // namespace toxal::physics
