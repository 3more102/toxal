#pragma once

#include "toxal/fvm/steady_heat_2d.hpp"
#include "toxal/fvm/heat_time_types.hpp"

#include <optional>

namespace toxal::fvm {


struct TransientHeat2DProblem {
    // Stationary geometry, sources, conductivity and boundary values.
    SteadyHeat2DProblem spatial;
    std::vector<double> volumetric_capacity_J_m3_K;
    std::vector<double> initial_temperature_K;
    double dt_s{};
    std::size_t steps{};
    HeatTimeScheme scheme{HeatTimeScheme::BackwardEuler};
    // When supplied, reject a step exceeding this absolute global or
    // individual-cell energy defect, in J. A failed step is never committed.
    std::optional<double> energy_limit_J;
};

struct HeatStepEnergy2D {
    double time_s{};
    double source_J{};
    double outward_J{};
    double stored_J{};
    double signed_balance_defect_J{}; // source - outward - stored
    double max_cell_balance_defect_J{};
    std::size_t linear_iterations{};
};

struct TransientHeat2DResult {
    HeatRunState state{HeatRunState::Complete};
    std::vector<double> temperature_K;  // last accepted state, or initial state
    std::vector<HeatStepEnergy2D> accepted;
    std::optional<HeatStepEnergy2D> rejected_energy;
    std::size_t factor_builds{};
    std::size_t multigrid_hierarchy_builds{};
};

// Fixed-step implicit conduction in a uniform orthogonal mesh. Positive
// storage makes even a pure prescribed-flux problem nonsingular. The method
// solves for increments; Crank-Nicolson averages endpoint face rates and
// may oscillate on underresolved stiff problems (no positivity guarantee).
[[nodiscard]] TransientHeat2DResult solve_transient_heat_2d(
    const TransientHeat2DProblem& problem, const linalg::SolverOptions& options = {});

} // namespace toxal::fvm
