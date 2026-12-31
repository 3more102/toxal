#pragma once
#include "toxal/physics/optical_fdtd_3d.hpp"

namespace toxal::optics {
// Matched directional temporal damping rates (s^-1) in two outer polynomial
// collars per enabled axis. A periodic backing lies beyond the collars.
// Zero thickness disables an axis and requires zero peak rate.
struct OpticalPml3DProfile {
    std::array<std::size_t,3> thickness_cells{};
    std::array<double,3> peak_rate_per_s{};
    unsigned grading_order{3};
};
// For component a, index0 is the derivative in axis (a+1)%3, index1 in
// (a+2)%3. Both parts live at their component's original Yee location.
// Preserve all twelve split arrays when restarting.
struct OpticalPml3DState {
    std::array<std::array<std::vector<double>,2>,3> electric;
    std::array<std::array<std::vector<double>,2>,3> scaled_magnetic_half;
};
struct OpticalPml3DResult {
    OpticalPml3DState state;
    double courant_ratio;
    // Positive instantaneous proxy V/2*(eps*|E|^2+|G_half|^2);
    // not the exact modified energy of the split-field dissipative scheme.
    double initial_energy_proxy,final_energy_proxy;
    double initial_max_split,peak_max_split;
};
// Equal split initialization, intended for pulses initially inside the
// undamped interior; arbitrary split initial conditions are allowed.
[[nodiscard]] OpticalPml3DState split_optical_pml_3d(const OpticalFdtd3DState&);
[[nodiscard]] OpticalFdtd3DState combine_optical_pml_3d(const OpticalPml3DState&);
// Genuine Berenger-style split-field PML in a homogeneous lossless passive
// dielectric, with matched E/G directional relaxation, no material interface.
// E at integer time and scaled G at previous half time. Strict unsplit 3D
// CFL and 0<=peak_rate*dt<=2 are required. No unconditional late-time
// stability or exact energy-monotonicity claim for heterogeneous/split media.
[[nodiscard]] OpticalPml3DResult solve_optical_fdtd_pml_3d(
    const OpticalFdtd3DGrid&,double dt_s,const OpticalPml3DProfile&,
    const OpticalPml3DState&,std::size_t steps);
}
