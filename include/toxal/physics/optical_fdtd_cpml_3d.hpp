#pragma once
#include "toxal/physics/optical_fdtd_3d.hpp"

namespace toxal::optics {
// Unsplit convolutional PML for a homogeneous passive dielectric. Two
// polynomial collars per enabled axis, periodic backing beyond them.
// Temporal rates sigma and alpha are normalized to inverse seconds;
// matching E/G directional rates do not depend on vacuum impedance.
struct OpticalCpml3DProfile {
    std::array<std::size_t,3> thickness_cells{};
    std::array<double,3> peak_rate_per_s{};
    std::array<double,3> alpha_rate_per_s{};
    std::array<double,3> peak_kappa{1.,1.,1.};
    unsigned grading_order{3};
};
struct OpticalCpml3DState {
    OpticalFdtd3DState field;
    // Memory of signed-unadjusted grid differences, at the target Yee
    // locations. For component a, 0/1 refer to derivative axes (a+1)%3
    // and (a+2)%3. Retain all 12 memory arrays when restarting.
    std::array<std::array<std::vector<double>,2>,3> electric_memory;
    std::array<std::array<std::vector<double>,2>,3> magnetic_memory_half;
};
struct OpticalCpml3DResult {
    OpticalCpml3DState state;
    double courant_ratio{};
    // Instantaneous positive field-only proxy, not a CPML Lyapunov energy.
    double initial_energy_proxy{},final_energy_proxy{};
    double peak_field{},peak_memory{};
};
[[nodiscard]] OpticalCpml3DState initialize_optical_cpml_3d(
    const OpticalFdtd3DState& field);
// Recursive convolution: psi'=b*psi+a*D; D_eff=D/kappa+psi'.
// b=exp[-(sigma/kappa+alpha)*dt], a=sigma*(b-1)/(kappa*(sigma+kappa*alpha)).
// Strict original 3-D CFL, 0<=sigma*dt,alpha*dt<=2 and 1<=kappa<=8.
// No unconditional long-time stability guarantee, heterogeneous materials,
// ports, dispersive/anisotropic media or physical device certification.
[[nodiscard]] OpticalCpml3DResult solve_optical_fdtd_cpml_3d(
    const OpticalFdtd3DGrid&,double dt_s,const OpticalCpml3DProfile&,
    const OpticalCpml3DState&,std::size_t steps);
// Geometric shell index counts axes strictly within their declared
// collar at that component's Yee location: 0 interior, 1 face,
// 2 edge, 3 corner. Not physical volumes or absorbing efficiencies.
using OpticalCpmlShellValues3D = std::array<double,4>;
struct OpticalCpmlShellCounts3D {
    std::array<std::size_t,4> electric_samples{},magnetic_samples{},active_histories{};
};
struct OpticalCpmlShellSnapshot3D {
    std::size_t step{};
    OpticalCpmlShellValues3D field_energy_proxy{},history_sum_squares{};
};
struct OpticalCpmlShellWindow3D {
    std::size_t start_step{},end_step{},snapshot_stride{1};
};
struct OpticalCpmlMonitored3DResult {
    OpticalCpml3DResult simulation;
    OpticalCpmlShellCounts3D counts;
    std::vector<OpticalCpmlShellSnapshot3D> snapshots;
    // Exact every-integer-step trapezoids of the numerical field-only proxy
    // in the requested finite window. Sparse trapezoids use snapshots only.
    OpticalCpmlShellValues3D discrete_integral{},sparse_integral{};
    OpticalCpmlShellValues3D sampling_difference{},sampling_error_bound{};
    OpticalCpmlShellValues3D maximum_observed_proxy{};
};
// Every integer sample in the requested window is reduced natively; only
// stride/endpoints are retained. Error bound refers to sparse integration of
// the observed discrete proxy (range bound per interval), not continuum
// time, flux/reflection, physical absorption, or CPML stability.
// Initial-state experiment, no driven source model.
[[nodiscard]] OpticalCpmlMonitored3DResult solve_monitored_optical_fdtd_cpml_3d(
    const OpticalFdtd3DGrid&,double dt_s,const OpticalCpml3DProfile&,
    const OpticalCpml3DState&,std::size_t steps,const OpticalCpmlShellWindow3D&);
} // namespace toxal::optics
