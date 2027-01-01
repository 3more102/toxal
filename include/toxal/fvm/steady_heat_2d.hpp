#pragma once

#include "toxal/fvm/heat_boundary_kind.hpp"
#include "toxal/linalg/solver_types.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <span>
#include <string>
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

// Optional nonlinear surface law on a whole Cartesian side. The base
// side must be an explicitly insulated OutwardFlux (empty callback).
// Diffuse-gray exchange to a declared isothermal enclosure, not radiosity,
// view-factor, gas radiation, or coupled fluid simulation.
struct ConvectionRadiationBoundary2D {
    double film_W_m2_K{};
    double emissivity{};
    double convection_ambient_K{300.};
    double radiation_ambient_K{300.};
};
struct RadiativeSteadyHeat2DOptions {
    linalg::SolverOptions linear_solver{};
    double minimum_temperature_K{1.},maximum_temperature_K{5000.};
    double absolute_cell_residual_W{1e-10},relative_cell_residual{1e-8};
    double absolute_face_residual_W{1e-12},relative_face_residual{1e-11};
    std::size_t maximum_newton_steps{40},maximum_backtracks{24},maximum_face_iterations{100};
};
enum class RadiativeSteadyHeat2DStatus {
    Converged,NewtonLimit,LinearFailure,LineSearchFailed,FaceResolutionFailure,NumericalFailure
};
struct RadiativeFaceAudit2D {
    std::size_t side{},face_index{},cell{};
    double cell_temperature_K{},surface_temperature_K{},area_m2{};
    double outward_conductive_W{},outward_convective_W{},outward_radiative_W{};
    double outward_total_W{},surface_balance_defect_W{},tangent_W_K{};
    std::size_t face_iterations{};
};
struct RadiativeNewtonStep2D {
    double residual_l2_W{},max_cell_residual_W{},residual_limit_W{},accepted_step{};
    std::size_t linear_iterations{};
};
struct RadiativeSteadyHeat2DResult {
    RadiativeSteadyHeat2DStatus status{RadiativeSteadyHeat2DStatus::NewtonLimit};
    std::vector<RadiativeNewtonStep2D> history;
    std::string diagnostic;
    // Qualified solution and face audits are returned only on Converged.
    std::vector<double> temperature_K,x_face_heat_W,y_face_heat_W;
    std::vector<RadiativeFaceAudit2D> nonlinear_faces;
    double generated_heat_W{},outward_heat_W{},signed_balance_defect_W{},max_cell_balance_defect_W{};
};
// Steady positive-temperature nonlinear two-point FVM. For each nonlinear
// side face, solve G(T_cell-T_surface) = A[h(T_surface-T_air)
// + emissivity*sigma*(T_surface^4-T_radiation^4)], G=k A/(half-cell distance).
// Exact implicit positive tangent used for SPD Newton linearization;
// backtracking enforces declared finite temperature range and decrease of
// independently reconstructed residual. Geometric multigrid not supported
// on this nonlinear entry point. No physical certification.
[[nodiscard]] RadiativeSteadyHeat2DResult solve_radiative_steady_heat_2d(
    const SteadyHeat2DProblem&,const std::array<std::optional<ConvectionRadiationBoundary2D>,4>&,
    std::span<const double> initial_temperature_K,const RadiativeSteadyHeat2DOptions& ={});

} // namespace toxal::fvm
