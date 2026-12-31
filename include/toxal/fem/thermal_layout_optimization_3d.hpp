#pragma once
#include "toxal/fem/diffusion_3d.hpp"

namespace toxal::fem {

// Continuous material interpolation, not binary topology or manufacturability.
struct ThermalLayoutOptimizationOptions3D {
    double low_conductivity{1.0};
    double high_conductivity{2.0};
    double material_volume_fraction{0.5};
    // Empty: one independent density per cell. Otherwise contiguous group
    // indices, one per cell, sharing the same density.
    std::vector<std::size_t> cell_groups;
    // Empty: uniform volume fraction. A supplied design must already satisfy
    // box constraints and the physical volume equality.
    std::vector<double> initial_group_fractions;
    std::size_t max_iterations{50};
    std::size_t max_line_search_trials{24};
    double initial_step{1.0};
    double armijo_fraction{1e-4};
    double projected_tolerance{1e-6};
    bool record_trial_designs{false};
};

enum class ThermalLayoutStop3D {
    ProjectedStationary,
    IterationLimit,
    LineSearchFailed
};

struct ThermalLayoutTrial3D {
    std::size_t iteration{};
    std::size_t backtrack{};
    double step{};
    double objective{};
    double volume_fraction{};
    double projected_step_norm{};
    bool accepted{};
    // Optional full trial density vector, including rejected trials.
    std::vector<double> group_fractions;
};

struct ThermalLayoutOptimizationResult3D {
    std::vector<double> group_fractions;
    std::vector<double> cell_fractions;
    std::vector<double> group_volume_weights;
    ScalarDiffusionSensitivity3DResult sensitivity;
    std::vector<ThermalLayoutTrial3D> trials;
    ThermalLayoutStop3D stop_reason{ThermalLayoutStop3D::IterationLimit};
    std::size_t evaluations{};
    std::size_t accepted_steps{};
    // Infinity norm of projection of a unit step along the normalized
    // volume-metric gradient (initial derivative scale is a floor).
    // Dimensionless local stationarity diagnostic.
    double projected_residual{};
};

// Minimize a fixed linear nodal objective under a physical-volume equality
// and box constraints, using the native P1 thermal discrete adjoint and
// projected gradient / bounded Armijo line search. Problem defines the fixed
// geometry/load/boundary data; all material inputs must be empty (optimizer
// supplies isotropic cell diffusivities). Anchored components only, as in
// the adjoint API. Accepted objectives strictly decrease; all evaluated
// densities satisfy the volume equality to 1e-12. The result is a feasible
// continuous layout and a local stationarity/stop diagnostic, not a globally
// optimal binary layout or physically fabricated material.
[[nodiscard]] ThermalLayoutOptimizationResult3D optimize_thermal_layout_3d(
    const ScalarDiffusion3DProblem& problem,
    std::span<const double> objective_weights,
    const ThermalLayoutOptimizationOptions3D& layout_options,
    const linalg::SolverOptions& solver_options = {}
);

} // namespace toxal::fem
