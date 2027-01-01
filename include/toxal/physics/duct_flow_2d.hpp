#pragma once

#include "toxal/fem/mesh2d.hpp"
#include "toxal/fem/triangle_h1.hpp"
#include "toxal/linalg/solver_types.hpp"

namespace toxal::physics {

struct DuctFlow2DProblem {
    fem::TriangleMesh2D cross_section; // metres, every boundary edge is a no-slip wall
    double dynamic_viscosity_pa_s{};
    double pressure_drop_pa_per_m{}; // signed -dp/dz
    fem::H1TriangleOrder order{fem::H1TriangleOrder::P2};
};

struct DuctFlow2DResult {
    // solution is the axial velocity (m/s) in H1DofManager2D order.
    linalg::SolverResult linear_solver;
    double area_m2{};
    double flow_rate_m3_per_s{};
    double mean_velocity_m_per_s{};
    double pressure_work_w_per_m{};
    double viscous_dissipation_w_per_m{};
};

// Steady, fully developed, unidirectional Newtonian flow in a straight duct.
// Solves -mu Laplacian(u_z) = -dp/dz. No entrance, inertia or turbulence model.
// Throws on invalid data, solver failure or unresolved nonzero pressure drive.
// The caller must establish one edge-connected, conforming mesh without overlaps.
[[nodiscard]] DuctFlow2DResult solve_duct_flow_2d(
    const DuctFlow2DProblem& problem,
    const linalg::SolverOptions& options = {}
);

} // namespace toxal::physics
