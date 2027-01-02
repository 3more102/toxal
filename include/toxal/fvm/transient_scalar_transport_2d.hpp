#pragma once

#include "toxal/fvm/transient_scalar_transport_1d.hpp"

namespace toxal::fvm {
struct TransientScalarTransport2DProblem {
    std::size_t nx{},ny{};
    double width_m{},height_m{},velocity_x_m_s{},velocity_y_m_s{};
    double diffusivity_x_m2_s{},diffusivity_y_m2_s{},duration_s{};
    std::vector<double> initial_concentration; // i + nx*j, periodic
    ScalarTransportFlux1D flux{ScalarTransportFlux1D::Upwind};
    ScalarTransportTime1D integrator{ScalarTransportTime1D::SSPRK2};
    double max_cfl{.9};
    std::size_t max_steps{1000000},max_stage_cell_updates{100000000};
};
struct TransientScalarTransport2DResult {
    std::vector<double> concentration;
    // Each oriented right/top face appears once, including the periodic seam.
    // Transport integrals include the perpendicular face length (unit depth),
    // so all ledger and mass quantities are normalized scalar times m².
    std::vector<double> x_face_transport_m2,y_face_transport_m2;
    std::size_t steps{};
    double dt_s{},actual_cfl{};
    double initial_integrated_concentration_m2{},final_integrated_concentration_m2{};
    double mass_drift_m2{},max_cell_balance_defect_m2{};
};
// Unsplit periodic Cartesian scalar transport with prescribed uniform vector
// velocity and positive diagonal diffusion. No velocity/pressure solve.
[[nodiscard]] TransientScalarTransport2DResult solve_transient_scalar_transport_2d(
    const TransientScalarTransport2DProblem&);
} // namespace toxal::fvm
