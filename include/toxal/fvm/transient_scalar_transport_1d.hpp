#pragma once

#include "toxal/fvm/steady_scalar_transport_1d.hpp"

namespace toxal::fvm {

enum class ScalarTransportTime1D { ForwardEuler, SSPRK2 };
struct TransientScalarTransport1DProblem {
    double length_m{}, velocity_m_s{}, diffusivity_m2_s{}, duration_s{};
    std::vector<double> initial_concentration; // periodic cells, increasing x
    ScalarTransportFlux1D flux{ScalarTransportFlux1D::Upwind};
    ScalarTransportTime1D integrator{ScalarTransportTime1D::SSPRK2};
    double max_cfl{.9};                       // advective+diffusive combined CFL
    std::size_t max_steps{1000000};
    std::size_t max_stage_cell_updates{100000000}; // explicit resource cap
};
struct TransientScalarTransport1DResult {
    std::vector<double> concentration;
    // Integrated +x scalar flux through each right face, m. Last face wraps
    // to the first cell, so it appears once.
    std::vector<double> integrated_face_transport_m;
    std::size_t steps{};
    double dt_s{}, actual_cfl{};
    double initial_integrated_concentration_m{}, final_integrated_concentration_m{};
    double mass_drift_m{}, max_cell_balance_defect_m{};
};

// Source-free, spatially uniform prescribed coefficients; periodic normalized
// scalar. Conservative monotone explicit finite volume, no fluid momentum or
// pressure solve. Rejects unsupported range, storage, CFL or work budget.
[[nodiscard]] TransientScalarTransport1DResult solve_transient_scalar_transport_1d(
    const TransientScalarTransport1DProblem&);

} // namespace toxal::fvm
