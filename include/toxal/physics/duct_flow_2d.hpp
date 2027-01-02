#pragma once

#include "toxal/fem/mesh2d.hpp"
#include "toxal/fem/triangle_h1.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <vector>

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

struct DuctWallShear2D {
    fem::BoundaryEdge2D edge; // canonical vertex pair
    double length_m{};
    double shear_pa{}; // mean axial traction exerted by fluid on wall
};

struct DuctRate2DResult {
    double pressure_drop_pa_per_m{}; // signed -dp/dz
    double mean_velocity_m_per_s{};
    double pressure_work_w_per_m{};
    double viscous_dissipation_w_per_m{};
    double wall_drag_n_per_m{};
    double momentum_defect_n_per_m{}; // pressure force minus integrated wall drag
    std::vector<double> velocity_m_per_s; // H1DofManager2D order
    std::vector<DuctWallShear2D> walls; // includes holes, in canonical edge order
};

// One unit-pressure solve prepares any number of signed rate queries for
// fixed geometry and viscosity. Solver diagnostics and tolerances refer to
// the unit solve only. Direct gradient traction is a discretization estimate
// and need not balance pressure exactly on a coarse mesh.
class DuctRateModel2D {
public:
    DuctRateModel2D(
        const fem::TriangleMesh2D& cross_section,
        double dynamic_viscosity_pa_s,
        fem::H1TriangleOrder order = fem::H1TriangleOrder::P2,
        const linalg::SolverOptions& options = {}
    );
    [[nodiscard]] const DuctFlow2DResult& unit_response() const noexcept { return unit_; }
    [[nodiscard]] DuctRate2DResult at_flow_rate(double signed_rate_m3_per_s) const;

private:
    DuctFlow2DResult unit_;
    std::vector<DuctWallShear2D> walls_;
};

} // namespace toxal::physics
