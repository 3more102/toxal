#pragma once
#include <array>
#include <cstddef>
#include <vector>

namespace toxal::optics {
// Homogeneous lossless nonmagnetic nondispersive positive dielectric,
// periodic Cartesian grid. SI spatial and time steps. Components use
// x-fast flattening i+nx*(j+ny*k). Electric components live on the forward
// axis edges, scaled magnetic components on the transverse face centers.
struct OpticalFdtd3DGrid {
    std::array<std::size_t,3> shape{};
    std::array<double,3> spacing_m{};
    double relative_permittivity{1};
};
struct OpticalFdtd3DState {
    std::array<std::vector<double>,3> electric;
    std::array<std::vector<double>,3> scaled_magnetic_half;
};
struct OpticalFdtd3DDiagnostics {
    // Positive normalized modified Yee energy; multiply by vacuum
    // permittivity for energy in joules when E and Z0*H have V/m units.
    double modified_energy;
    // Max absolute c*dt-scaled discrete Gauss divergence, homogeneous
    // epsilon included for D. Arbitrary initial divergence is reported
    // and preserved, not silently removed.
    double max_scaled_electric_flux_divergence;
    double max_scaled_magnetic_divergence;
};
struct OpticalFdtd3DResult {
    OpticalFdtd3DState state;
    double courant_ratio;
    OpticalFdtd3DDiagnostics initial, final;
};
// Strict 3D CFL c*dt*sqrt(dx^-2+dy^-2+dz^-2)/sqrt(epsilon_r)<1.
// E integer step, scaled H preceding half step. Returns copied state for
// zero steps; returned state can be passed back to continue staggering.
[[nodiscard]] OpticalFdtd3DResult solve_optical_fdtd_3d_periodic(
    const OpticalFdtd3DGrid&,double dt_s,const OpticalFdtd3DState&,std::size_t steps);
}
