#pragma once

#include <cstddef>
#include <vector>

namespace toxal::fvm {

// Source-free normalized passive concentration, constant given velocity and
// diffusivity, orthogonal 1D cells and two prescribed boundary concentrations.
// Does not solve continuity/momentum, pressure, or fluid velocity.
enum class ScalarTransportFlux1D { Upwind, ExponentialFitted };

struct SteadyScalarTransport1DProblem {
    std::size_t cells{};
    double length_m{};
    double velocity_m_s{};
    double diffusivity_m2_s{};
    double left_concentration{};
    double right_concentration{};
    ScalarTransportFlux1D flux{ScalarTransportFlux1D::ExponentialFitted};
};

struct SteadyScalarTransport1DResult {
    std::vector<double> concentration; // cell center, increasing x
    // Signed flux of normalized scalar in +x, m/s, n+1 faces.
    // Flux is independently recomputed from published concentrations.
    std::vector<double> face_flux_m_s;
    double max_cell_balance_defect_m_s{};
    double net_outward_flux_m_s{};
};

// Linear conservative direct elimination of shared face flux, O(n) time/memory.
// Requires finite positive length/diffusivity, concentrations in [0,1],
// 1<=cells<=1,000,000. Rejects unsupported coefficient/range conditions.
[[nodiscard]] SteadyScalarTransport1DResult solve_steady_scalar_transport_1d(
    const SteadyScalarTransport1DProblem& problem);

} // namespace toxal::fvm
