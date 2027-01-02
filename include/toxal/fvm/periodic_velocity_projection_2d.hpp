#pragma once
#include <cstddef>
#include <vector>

namespace toxal::fvm {
// Uniform periodic Cartesian staggered grid, face velocities caller-supplied.
// u[i+nx*j] crosses the right face, v[i+nx*j] the top face. Each seam appears
// once. No fluid momentum/time advancement, pressure boundary or turbulence.
struct PeriodicVelocityProjection2DProblem {
    std::size_t nx{},ny{};
    double width_m{},height_m{};
    std::vector<double> x_velocity_m_s,y_velocity_m_s;
    std::size_t max_transform_terms{100000000}; // count: 5*nx*ny*(nx+ny)
    double max_condition_number{1e12}; // nonzero discrete Laplacian modes
};
struct PeriodicVelocityProjection2DResult {
    std::vector<double> x_velocity_m_s,y_velocity_m_s;
    std::vector<double> potential_m2_s; // mean-free velocity-correction potential, NOT pressure in Pa
    std::size_t transform_terms{};
    double laplacian_condition_number{};
    double divergence_before_rms_s_inv{},divergence_after_rms_s_inv{},divergence_after_max_s_inv{};
    double x_mean_drift_m_s{},y_mean_drift_m_s{},potential_mean_m2_s{};
    double energy_before{},energy_after{},correction_energy{}; // 1/2 sum |v|² area, no mass density
    double orthogonality_defect{},energy_balance_defect{};     // same units as above
    double max_gradient_consistency_m_s{};                    // v0-v1 vs gradient of returned potential
};
// Exact discrete gradient/divergence symbols; separable direct DFT,
// bounded O(nx*ny*(nx+ny)) work, zero-mean gauge, no iterative convergence.
[[nodiscard]] PeriodicVelocityProjection2DResult project_periodic_velocity_2d(
    const PeriodicVelocityProjection2DProblem&);
} // namespace toxal::fvm
