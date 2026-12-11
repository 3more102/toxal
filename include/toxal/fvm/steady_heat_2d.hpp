#pragma once

#include "toxal/fvm/heat_boundary_kind.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace toxal::fvm {

struct HeatBoundary2D {
    HeatBoundaryKind kind{HeatBoundaryKind::OutwardFlux};
    // At each boundary face center: outward W/m² for OutwardFlux, prescribed
    // kelvin for Temperature, ambient kelvin for Convection. Empty means
    // insulated only for OutwardFlux.
    std::function<double(double x_m,double y_m)> value;
    double film_W_m2_K{};
};

struct SteadyHeat2DProblem {
    std::size_t nx{}, ny{};
    double width_m{}, height_m{}, depth_m{1.0};
    // For scalar, cellwise material, in order i+nx*j, from the origin.
    std::vector<double> conductivity_W_m_K;
    // Optional signed cell-average source; empty means zero.
    std::vector<double> source_W_m3;
    // West, east, south, north. At least one temperature anchor is required.
    std::array<HeatBoundary2D,4> boundary;
    // Opt-in geometric Galerkin V-cycle. SolverOptions::preconditioner must
    // be None when enabled; the cycle replaces the standard preconditioner.
    bool geometric_multigrid{};
};

struct SteadyHeat2DResult {
    linalg::SolverResult linear_solver; // solution holds cell-centered kelvin
    // Signed heat (W) crossing each face in +x/+y directions, not flux density.
    // x: i+(nx+1)*j; y: i+nx*j. Each interior face is assembled and stored once.
    // Empty when the solver has not converged.
    std::vector<double> x_face_heat_W, y_face_heat_W;
    double generated_heat_W{}, outward_heat_W{}, signed_balance_defect_W{};
    double max_cell_balance_defect_W{};
};

// Steady two-point flux through orthogonal Cartesian cells. Internal faces
// use series half-cell resistances. Convection adds a film resistance. This
// is not a model for anisotropy, radiation or non-orthogonal geometry.
[[nodiscard]] SteadyHeat2DResult solve_steady_heat_2d(
    const SteadyHeat2DProblem& problem, const linalg::SolverOptions& options = {});

} // namespace toxal::fvm
