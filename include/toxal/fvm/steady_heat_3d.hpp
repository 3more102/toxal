#pragma once

#include "toxal/fvm/heat_boundary_kind.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace toxal::fvm {

struct HeatBoundary3D {
    HeatBoundaryKind kind{HeatBoundaryKind::OutwardFlux};
    // At the face center: outward W/m² for flux, prescribed kelvin for
    // temperature, ambient kelvin for convection. Empty flux means insulated.
    std::function<double(double x_m,double y_m,double z_m)> value;
    double film_W_m2_K{};
};

struct SteadyHeat3DProblem {
    std::size_t nx{}, ny{}, nz{};
    double width_m{}, height_m{}, depth_m{};
    // Orthogonal Cartesian cells from the origin in i+nx*(j+ny*k) order.
    std::vector<double> conductivity_W_m_K;
    // Optional signed cell-average volumetric generation.
    std::vector<double> source_W_m3;
    // x-low, x-high, y-low, y-high, z-low, z-high; at least one anchor.
    std::array<HeatBoundary3D,6> boundary;
    // Opt-in symmetric Galerkin V-cycle in place of a standard CG preconditioner.
    // SolverOptions::preconditioner must be None when enabled.
    bool geometric_multigrid{};
    // Optional diagonal conductivity tensor aligned to the Cartesian axes:
    // k_xx, k_yy, k_zz (W/m/K), each in the same cell order as scalar data.
    // Supply either the scalar field or all three positive directional fields.
    std::array<std::vector<double>,3> diagonal_conductivity_W_m_K{};
    // Optional face coordinates for x, y and z. An empty axis is uniform.
    // Otherwise provide n+1 strictly increasing positions in metres,
    // starting at 0 and ending at that axis's declared domain length.
    std::array<std::vector<double>,3> axis_faces_m{};
};

struct SteadyHeat3DResult {
    linalg::SolverResult linear_solver; // cell-centered temperature in kelvin
    // Heat rates (W), signed in the positive coordinate directions, with
    // x indexing fastest. X faces: (nx+1,ny,nz); Y: (nx,ny+1,nz);
    // Z: (nx,ny,nz+1). An interior face is stored once. All three arrays are
    // empty if the solver has not converged.
    std::vector<double> x_face_heat_W, y_face_heat_W, z_face_heat_W;
    double generated_heat_W{}, outward_heat_W{}, signed_balance_defect_W{};
    double max_cell_balance_defect_W{};
};

// Steady conduction with two-point, resistance-weighted face flux.
// Orthogonal cells, scalar or axis-aligned diagonal conductivity only.
// No off-diagonal terms or radiation. Standard CG options: None, Jacobi, IC(0).
[[nodiscard]] SteadyHeat3DResult solve_steady_heat_3d(
    const SteadyHeat3DProblem& problem, const linalg::SolverOptions& options = {});

// Optional warm start on the same grid and in the same cell order. A nonempty
// field must contain one finite value per cell. As in CG, relative tolerance
// is measured against the initial residual; set a fixed absolute threshold
// when comparing different seed fields at a common accuracy.
[[nodiscard]] SteadyHeat3DResult solve_steady_heat_3d(
    const SteadyHeat3DProblem& problem, const linalg::SolverOptions& options,
    std::span<const double> initial_temperature_K);

// Non-overlapping steady-clock phases. Grid time includes boundary callback
// evaluations. The hierarchy phase is geometric multigrid setup only;
// Jacobi and IC(0) setup stay inside linear_solver_seconds. Audit stays
// zero when convergence fails. Teardown is not counted.
struct SteadyHeat3DTimings {
    double grid_seconds{};
    double assembly_seconds{};
    double multigrid_setup_seconds{};
    double linear_solver_seconds{};
    double heat_audit_seconds{};
    // Nested inside linear_solver_seconds; do not add to the outer phases.
    linalg::ConjugateGradientTimings cg;
};

// Opt-in profiling. The timings record is reset for every call; a throwing
// call may have only partial timings. Results and stopping rules are unchanged.
[[nodiscard]] SteadyHeat3DResult solve_steady_heat_3d(
    const SteadyHeat3DProblem& problem, const linalg::SolverOptions& options,
    std::span<const double> initial_temperature_K, SteadyHeat3DTimings& timings);

} // namespace toxal::fvm
