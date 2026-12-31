#pragma once
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::optics {
inline constexpr double optical_speed_of_light=299792458.0;
struct OpticalFdtd1DResult {
    // E at integer step; scaled magnetic field Z0 H at the preceding half step.
    std::vector<double> electric;
    std::vector<double> scaled_magnetic_half;
    double courant_ratio;
    // Normalized discrete modified energy per unit transverse area. Multiply
    // by vacuum permittivity for J/m^2 if the fields have units V/m.
    double initial_modified_energy;
    double final_modified_energy;
};
// Lossless nonmagnetic nondispersive positive epsilon_r on E nodes; periodic
// 1D Yee grid, E_i at i*dx, Z0 H_i at (i+1/2)*dx and t=-dt/2 initially.
// dx,dt SI units. Strict sub-CFL with a small floating-point safety margin.
// Input spans never mutated, including on exception. Zero steps returns the
// original staggered state; result may be supplied directly for restarting.
[[nodiscard]] OpticalFdtd1DResult solve_optical_fdtd_1d_periodic(
    double dx_m,double dt_s,std::span<const double> relative_permittivity,
    std::span<const double> electric,
    std::span<const double> scaled_magnetic_half,std::size_t steps);
// Finite interval, N electric nodes including both boundaries and N-1
// magnetic edges. The two real dimensionless admittances (Z0*Y) are passive
// and nonnegative; zero is a reflecting magnetic-wall termination.
// Matched continuum normal incidence uses sqrt(epsilon_r) at each end.
// This is a local impedance boundary, not a PML.
struct OpticalFdtd1DOpenResult {
    std::vector<double> electric;
    std::vector<double> scaled_magnetic_half;
    double courant_ratio;
    double initial_modified_energy;
    double final_modified_energy;
    // Normalized removed energy, compatible with modified_energy units.
    double left_removed_energy;
    double right_removed_energy;
};
[[nodiscard]] OpticalFdtd1DOpenResult solve_optical_fdtd_1d_open(
    double dx_m,double dt_s,std::span<const double> relative_permittivity,
    std::span<const double> electric,std::span<const double> scaled_magnetic_half,
    double left_admittance,double right_admittance,std::size_t steps);
}
