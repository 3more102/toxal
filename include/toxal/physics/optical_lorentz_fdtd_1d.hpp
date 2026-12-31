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
}
