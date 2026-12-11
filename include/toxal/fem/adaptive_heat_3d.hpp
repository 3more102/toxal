#pragma once

#include "toxal/fem/transient_heat_3d.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace toxal::fem {

// Experimental fixed-mesh temporal adaptivity for the existing P1 tetrahedral
// solver. Prescribed time-varying sources, Dirichlet/Neumann/Robin data,
// scalar/tensor conductivity and volumetric heat capacity are supported.
// Temperature-dependent nonlinear constitutive laws remain unsupported.
struct AdaptiveHeat3DOptions {
    TransientHeat3DScheme scheme{TransientHeat3DScheme::CrankNicolson};
    double start_time{0.0};
    double end_time{1.0};
    double initial_step{0.1};
    double min_step{1.0e-6};
    double max_step{0.25};
    double absolute_tolerance{1.0e-6};
    double relative_tolerance{1.0e-4};
    std::size_t max_attempts{10000U};
    linalg::SolverOptions solver_options{};
    // Emits the Dirichlet-projected initial field (index 0) and accepted
    // macro-step fields only. Rejected/full-step trials are never published.
    // The vector reference is valid only during the callback; exceptions propagate.
    std::function<void(std::size_t, double, const std::vector<double>&)> on_step;
    // Opt in to a lower peak ownership budget: discard the completed full
    // trial's matrices, dynamic endpoints and IC(0) factor before the refined
    // solve. The full temperature still drives the same error estimator.
    // Full-trial caching across attempts is lost; half-step reuse is unchanged.
    bool release_full_trial_cache{false};
    // Drop the half-step slot after both half solves complete, before the
    // next full trial. Reuse within the pair remains intact, but identical
    // half operators and factors must be rebuilt across attempts.
    bool release_half_trial_cache_after_pair{false};
};

struct AdaptiveHeatAttempt3D {
    double start_time{};
    double attempted_step{};
    // RMS over all nodal DOFs of the Richardson-scaled local error,
    // normalized with abs_tol + rel_tol*max(|T_old|, |T_2half|).
    double normalized_error{};
    bool accepted{};
};

struct AdaptiveHeat3DResult {
    std::vector<double> temperature;
    double final_time{};
    std::size_t accepted_steps{};
    std::size_t rejected_steps{};
    std::vector<AdaptiveHeatAttempt3D> attempts;
    // Each entry combines the two accepted half-step energy budgets.
    std::vector<TransientHeatStepDiagnostics3D> diagnostics;
    // Two solver diagnostics per accepted time step; temperature vectors
    // are omitted because the full adaptive field history is not retained.
    std::vector<linalg::SolverResult> substep_solvers;

    // Number of step-operator builds in each adaptive trial slot. A cached
    // operator is reused only when dt, scheme and both endpoint Robin matrices
    // are identical.
    std::size_t full_step_operator_builds{};
    std::size_t half_step_operator_builds{};
    // Exact-matrix IC(0) factor builds per slot; zero for other preconditioners.
    std::size_t full_step_ic0_factor_builds{};
    std::size_t half_step_ic0_factor_builds{};
};

// Compare a full step with two half steps from the same initial nodal state.
// Accept the two-half-step field, not an extrapolation. Rejected attempts
// never modify the accepted field or its energy diagnostics.
// p=1 for backward Euler, p=2 for Crank-Nicolson. If the absolute clock
// materially rounds the midpoint, use the represented substep widths and
// their corresponding Richardson weight. A missing midpoint fails closed.
// Prepares static mesh/material/load operators once per study and caches
// separate full-step and half-step systems across trials. Step operators are
// reused only when dt, scheme and endpoint Robin matrices match exactly.
// Cached CG reuses IC(0) only when the constrained CSR system is identical.
// The optional release policies can give up full- or half-cache reuse across trials.
// Throws on invalid options, solver failure, unreachable tolerance at
// min_step, non-advancing floating-point time, or max_attempts exhaustion.
[[nodiscard]] AdaptiveHeat3DResult solve_adaptive_heat_3d(
    const TransientHeat3DProblem& problem,
    const AdaptiveHeat3DOptions& options = {}
);

} // namespace toxal::fem
