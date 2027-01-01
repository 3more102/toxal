#pragma once

#include "toxal/fvm/heat_time_types.hpp"
#include "toxal/fvm/steady_heat_3d.hpp"

#include <array>
#include <optional>

namespace toxal::fvm {

// A piecewise-constant multiplier of a signed spatial heat load.
// The first segment must start at exactly zero, times strictly increase,
// and the final segment continues to the end of the run. An empty schedule
// means a constant multiplier of one. Scales must be finite and nonnegative.
struct HeatSourceSegment3D {
    double start_s{};
    double scale{1.};
};

struct TransientHeat3DProblem {
    // Geometry, conductivity, spatial source shape and boundaries are fixed.
    // Unlike steady heat, the transient problem can have all flux boundaries.
    SteadyHeat3DProblem spatial;
    std::vector<double> volumetric_capacity_J_m3_K;
    std::vector<double> initial_temperature_K;
    double dt_s{};
    std::size_t steps{};
    HeatTimeScheme scheme{HeatTimeScheme::BackwardEuler};
    // Optional absolute energy gate for both the domain and each cell (J).
    std::optional<double> energy_limit_J;
    // Each fixed step uses the time average over its interval. To resolve
    // temperature dynamics at a switch, put it on a step boundary or adapt.
    std::vector<HeatSourceSegment3D> source_schedule;
    // Independent multiplier shared by all prescribed OutwardFlux walls.
    // Temperature and convection walls are unaffected. The outward sign
    // convention is unchanged (negative flux heats the domain).
    std::vector<HeatSourceSegment3D> outward_flux_schedule;
    // Optional independent overrides (x-, x+, y-, y+, z-, z+). A nonempty
    // entry replaces the shared schedule and requires an OutwardFlux wall.
    std::array<std::vector<HeatSourceSegment3D>,6> face_outward_flux_schedule{};
};

struct HeatStepEnergy3D {
    double time_s{};
    double source_J{};
    double outward_J{};
    double stored_J{};
    double signed_balance_defect_J{}; // source - outward - stored
    double max_cell_balance_defect_J{};
    std::size_t linear_iterations{};
};

struct TransientHeat3DResult {
    HeatRunState state{HeatRunState::Complete};
    std::vector<double> temperature_K; // last accepted state, or initial state
    std::vector<HeatStepEnergy3D> accepted;
    std::optional<HeatStepEnergy3D> rejected_energy;
    std::size_t factor_builds{};
    std::size_t multigrid_hierarchy_builds{};
};

// Fixed-step implicit integration with positive cell heat capacity and a
// reusable CSR operator. Crank–Nicolson can oscillate for stiff modes if the
// timestep is too large. A rejected step does not modify the returned field.
[[nodiscard]] TransientHeat3DResult solve_transient_heat_3d(
    const TransientHeat3DProblem& problem, const linalg::SolverOptions& options = {});

// Fixed-step, two-stage L-stable SDIRK(2) on the same stationary FVM
// spatial operator and positive fixed capacity. Both stages share one
// matrix/factor. Energy ledger uses positive SDIRK stage weights, and only
// the complete accepted macro step is published. The legacy scheme member
// must retain its default BackwardEuler value; this explicit API selects SDIRK2.
// Interval-mean scheduled loads preserve their integrated input; second-order
// accuracy applies to smooth/constant loads and exactly step-aligned switches,
// not arbitrary within-step discontinuities. L-stable does not mean a
// positivity-preserving step or rigorous continuum error bound.
[[nodiscard]] TransientHeat3DResult solve_transient_heat_sdirk2_3d(
    const TransientHeat3DProblem& problem, const linalg::SolverOptions& options = {});

// Diagnostic for the continuous-in-time, spatially discretized heat equation.
// For positive diagonal capacity and symmetric nonnegative face conductances,
// the mass-norm semigroup is contractive. The piecewise-linear reconstruction
// residual is integrated with a convex endpoint estimate, splitting every
// prescribed load switch. This is floating-point numerical evidence, not a
// directed-rounding interval or a spatial-continuum error certificate.
struct HeatTemporalResidualRow3D {
    double time_s{};
    double interval_residual_bound_K_sqrt_J_per_K{};
    double cumulative_residual_bound_K_sqrt_J_per_K{};
    std::size_t load_subintervals{};
};
struct HeatTemporalResidualResult3D {
    TransientHeat3DResult integration;
    std::vector<HeatTemporalResidualRow3D> residual;
};
[[nodiscard]] HeatTemporalResidualResult3D audit_transient_heat_3d(
    const TransientHeat3DProblem& problem, const linalg::SolverOptions& options = {});

struct AdaptiveTransientHeat3DProblem {
    SteadyHeat3DProblem spatial;
    std::vector<double> volumetric_capacity_J_m3_K;
    std::vector<double> initial_temperature_K;
    double end_time_s{};
    double initial_step_s{};
    double min_step_s{};
    double max_step_s{};
    // Absolute local endpoint tolerance in the maximum norm, not a
    // bound on global accumulated temperature error.
    double local_error_limit_K{};
    std::size_t max_attempts{10000};
    HeatTimeScheme scheme{HeatTimeScheme::BackwardEuler};
    // Gate applied separately to each of the two retained substeps.
    std::optional<double> energy_limit_J;
    // Opt-in: retain exact-step matrices and their factors or
    // hierarchies. Reduces repeated setup at the cost of higher peak RAM.
    bool reuse_step_operators{false};
    // Adaptive attempts are clipped at every source or wall-flux switch, so no accepted
    // substep spans a discontinuity.
    std::vector<HeatSourceSegment3D> source_schedule;
    // Independent multiplier shared by all prescribed OutwardFlux walls.
    // Temperature and convection walls are unaffected. The outward sign
    // convention is unchanged (negative flux heats the domain).
    std::vector<HeatSourceSegment3D> outward_flux_schedule;
    // Optional independent overrides (x-, x+, y-, y+, z-, z+). A nonempty
    // entry replaces the shared schedule and requires an OutwardFlux wall.
    std::array<std::vector<HeatSourceSegment3D>,6> face_outward_flux_schedule{};
    // Valid in [1, 5]. The default retains two operators when reuse is enabled.
    // Enlarging the cache retains whole operators, not just scalar metadata.
    std::size_t step_operator_cache_slots{2};
};

enum class AdaptiveHeatStop3D { Complete, AttemptLimit, MinimumStep, TimeResolution };
enum class AdaptiveHeatDecision3D { Accepted, TemperatureError, LinearNonconvergence, EnergyLimit };

struct AdaptiveHeatAttempt3D {
    double start_time_s{};
    double duration_s{};
    AdaptiveHeatDecision3D decision{};
    std::optional<double> estimated_error_K;
};

struct AdaptiveTransientHeat3DResult {
    AdaptiveHeatStop3D state{AdaptiveHeatStop3D::Complete};
    double time_s{}; // last accepted macro-step endpoint
    std::vector<double> temperature_K;
    std::vector<HeatStepEnergy3D> accepted_substeps;
    std::vector<AdaptiveHeatAttempt3D> attempts;
    std::size_t factor_builds{}; // includes discarded trials
    std::size_t multigrid_hierarchy_builds{};
    std::size_t matrix_builds{};
};

// Two substeps form the accepted field and energy ledger. Materially rounded
// clock intervals use their represented widths in each substep and the error
// estimate. A full step is only an error witness. Rejected attempts never update
// state; TimeResolution stops before a trial without a representable midpoint.
[[nodiscard]] AdaptiveTransientHeat3DResult solve_adaptive_transient_heat_3d(
    const AdaptiveTransientHeat3DProblem& problem, const linalg::SolverOptions& options = {});

} // namespace toxal::fvm
