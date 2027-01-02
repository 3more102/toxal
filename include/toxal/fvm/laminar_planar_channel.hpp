#pragma once
#include <vector>

namespace toxal::fvm {

// Fully developed steady Newtonian planar channel flow parallel to the walls.
// No cross-flow, inertia, pressure solve, or turbulence. Uniform cross-stream
// cells; viscosity is positive constant within each cell and may jump.
struct LaminarPlanarChannelProblem {
    double channel_height_m{};
    double dp_dx_Pa_m{}; // signed imposed pressure gradient; negative drives +x
    double lower_wall_velocity_m_s{},upper_wall_velocity_m_s{};
    std::vector<double> dynamic_viscosity_Pa_s;
};
struct LaminarPlanarChannelResult {
    std::vector<double> cell_center_velocity_m_s,cell_average_velocity_m_s;
    // Shared velocity and signed xy shear (mu du/dy) at all n+1 faces.
    std::vector<double> face_velocity_m_s,face_shear_Pa;
    double volume_flow_per_unit_span_m2_s{};
    double max_cell_momentum_defect_Pa{};
    double signed_global_momentum_defect_Pa{};
};

// Piecewise exact conservative finite-volume shear integration and local
// quadratic reconstruction; no iteration, O(n) time/memory. Reject unsupported
// data, working-range arithmetic, or n outside 1..1,000,000.
[[nodiscard]] LaminarPlanarChannelResult solve_laminar_planar_channel(
    const LaminarPlanarChannelProblem&);
} // namespace toxal::fvm
