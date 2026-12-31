#pragma once
#include "toxal/physics/optical_fdtd_1d.hpp"
namespace toxal::optics {
// Single passive Lorentz pole per electric grid node. Polarization P is
// divided by epsilon0; v = d(P/epsilon0)/dt / omega0. Both have E units.
// Zero strength is nondispersive and requires zero oscillator state.
struct LorentzDielectric1D {
    double epsilon_infinity;
    double strength;
    double resonance_rad_s;
    double damping_rad_s;
};
struct LorentzFdtd1DResult {
    std::vector<double> electric, scaled_magnetic_half;
    std::vector<double> polarization, scaled_polarization_velocity;
    double courant_ratio;
    double initial_modified_energy,final_modified_energy;
    double dissipated_energy;
};
// Passive periodic 1D staggered Yee + time-centered local Lorentz ADE.
// E/P/v at integer times, Z0 H at preceding half step, strict CFL based
// on epsilon_infinity. No source, PML, nonlinear or material fit.
// Energy normalized by epsilon0 (multiply by epsilon0 for J/m^2 with E
// in V/m); dissipated energy is the discrete nonnegative damping ledger.
// Complete result state is directly restartable; input spans immutable.
[[nodiscard]] LorentzFdtd1DResult solve_lorentz_fdtd_1d_periodic(
    double dx_m,double dt_s,std::span<const LorentzDielectric1D> material,
    std::span<const double> electric,std::span<const double> scaled_magnetic_half,
    std::span<const double> polarization,std::span<const double> scaled_polarization_velocity,
    std::size_t steps);

// All energies are epsilon0-normalized per transverse area. Field
// correction is signed; modified field energy includes this term.
struct LorentzFdtdEnergySample1D {
    std::size_t step{};
    double electric_energy{},magnetic_half_energy{},stagger_correction{};
    double polarization_potential{},polarization_kinetic{};
    double modified_field_energy{},modified_total_energy{};
    double cumulative_source_in{},cumulative_source_out{};
    double cumulative_damping{},cumulative_material_exchange{};
    // Defects of U-U0-W_source+W_damping and
    // U_pol-U_pol0-W_exchange+W_damping (signed).
    double total_balance_defect{},polarization_balance_defect{};
    double total_relative_defect{},polarization_relative_defect{};
};
struct DrivenLorentzFdtd1DResult {
    LorentzFdtd1DResult state;
    std::vector<LorentzFdtdEnergySample1D> ledger;
    double maximum_sampled_relative_total_defect{};
    double maximum_sampled_relative_polarization_defect{};
};
// Ampere increment at node i during step j: source[j*n+i] is the
// impressed additive displacement increment, divided by epsilon0 (E units).
// For prescribed J_mid it equals -dt*J_mid/epsilon0. An empty span means
// zero forcing. No interpolation or unmodeled external load.
// Ledger includes step zero, integer stride multiples and final step.
// Audits are discrete numerical diagnostics, not physical certificates.
[[nodiscard]] DrivenLorentzFdtd1DResult solve_driven_lorentz_fdtd_1d_periodic(
    double dx_m,double dt_s,std::span<const LorentzDielectric1D> material,
    std::span<const double> electric,std::span<const double> scaled_magnetic_half,
    std::span<const double> polarization,std::span<const double> scaled_polarization_velocity,
    std::size_t steps,std::span<const double> source_increment,
    std::size_t ledger_stride=1);
}
