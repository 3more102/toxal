#pragma once

#include "toxal/fem/diffusion_3d.hpp"

namespace toxal::fem {

struct ThermalNodalObservation3D {
    std::size_t node{};
    double measured_value{};
    double weight{1.}; // positive declared statistical/numerical objective weight
};
struct ThermalInverseExperiment3D {
    // No material fields: the inverse model supplies shared cell conductivity.
    // All experiments use identical mesh coordinates and cell ordering.
    ScalarDiffusion3DProblem model;
    std::vector<ThermalNodalObservation3D> observations;
};
struct ThermalConductivityInverseOptions3D {
    // One contiguous group label per cell. Each group has one conductivity.
    std::vector<std::size_t> cell_groups;
    std::vector<double> lower,upper,prior;
    // Empty defaults to prior. Otherwise feasible initial group conductivity.
    std::vector<double> initial;
    double regularization{0.}; // 0.5 lambda * ||(k-prior)/(upper-lower)||^2
    std::size_t max_iterations{100};
    std::size_t max_line_search_trials{24};
    double projected_tolerance{1e-7}; // normalized-box stationarity
};

struct ThermalConductivityEvaluation3D {
    double objective{},data_misfit{},regularization{};
    std::vector<double> gradient; // derivative with respect to physical group k
    std::vector<std::vector<double>> predicted_observations;
    std::size_t direct_solves{},sensitivity_calls{}; // each sensitivity call solves primal + adjoint
};
enum class ThermalInverseStop3D {ProjectedStationary,IterationLimit,LineSearchFailed};
struct ThermalInverseTrial3D {
    std::size_t iteration{},backtrack{};
    double step{},objective{},data_misfit{},regularization{};
    bool accepted{};
    std::vector<double> conductivity;
};
struct ThermalConductivityInverseResult3D {
    std::vector<double> group_conductivity;
    ThermalConductivityEvaluation3D evaluation;
    std::vector<ThermalInverseTrial3D> trials;
    ThermalInverseStop3D stop_reason{ThermalInverseStop3D::IterationLimit};
    std::size_t accepted_steps{},direct_solves{},sensitivity_calls{};
    double projected_residual{};
};

// Weighted residual objective, explicit regularization, native existing
// stationary P1 cellwise-isotropic discrete adjoints. An actual direct solve
// forms the residual weights; one sensitivity call per experiment computes
// primal+adjoint using the existing shared stiffness path. Throws on invalid
// data or a failed subsolve. Fixed, anchored model only.
[[nodiscard]] ThermalConductivityEvaluation3D evaluate_thermal_conductivity_observations_3d(
    std::span<const ThermalInverseExperiment3D> experiments,
    std::span<const double> group_conductivity,
    const ThermalConductivityInverseOptions3D& inverse,
    const linalg::SolverOptions& solver_options={});

// Box-constrained projected-gradient Armijo search in normalized group
// coordinates, with bounded secant step estimates. Rejected trials solve
// only the forward problems. This is a local inverse problem, not a
// uniqueness certificate, global design optimum or physical calibration.
[[nodiscard]] ThermalConductivityInverseResult3D fit_thermal_conductivity_3d(
    std::span<const ThermalInverseExperiment3D> experiments,
    const ThermalConductivityInverseOptions3D& inverse,
    const linalg::SolverOptions& solver_options={});

} // namespace toxal::fem
