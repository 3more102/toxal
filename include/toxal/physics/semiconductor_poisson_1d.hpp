#pragma once
#include <cstddef>
#include <optional>
#include <vector>

namespace toxal::physics {

// Educational equilibrium, nondegenerate, fully ionized bipolar
// semiconductor on a uniform 1D mesh, not a transport/TCAD device model.
// Net donor-minus-acceptor density is sampled at every node [m^-3].
// Potential is referenced to the common intrinsic equilibrium Fermi level.
struct SemiconductorPoisson1DProblem {
    double length_m{};
    double relative_permittivity{};
    double temperature_K{};
    double intrinsic_density_per_m3{};
    std::vector<double> net_doping_per_m3;
    // Omitted endpoints use the local charge-neutral Boltzmann potential.
    // Specified endpoints are electrostatic Dirichlet values, not
    // separate quasi-Fermi voltages or transport bias conditions.
    std::optional<double> left_potential_V;
    std::optional<double> right_potential_V;
};
struct SemiconductorPoisson1DOptions {
    std::size_t max_iterations{100};
    std::size_t max_backtracks{40};
    double relative_tolerance{1e-10};
};
struct SemiconductorPoisson1DResult {
    double thermal_voltage_V{};
    double intrinsic_debye_length_m{};
    std::vector<double> coordinates_m;
    std::vector<double> potential_V;
    std::vector<double> electron_density_per_m3;
    std::vector<double> hole_density_per_m3;
    std::vector<double> charge_C_per_m3;
    std::vector<double> face_electric_field_V_per_m; // between adjacent nodes
    std::size_t newton_iterations{};
    std::size_t line_search_backtracks{};
    double normalized_residual{}; // max scaled interior FD residual
    bool converged{};
};
// Solves -L_D^2 u'' + sinh(u) = N_net/(2 n_i), u=phi/V_T, by
// uniform second-order finite differences and damped Newton with
// a positive tridiagonal Jacobian. Bounds thermal potential |u|<=80.
// No drift/diffusion current, recombination, Fermi-Dirac degeneracy,
// quantum effects, oxide/interface charge or physical calibration.
[[nodiscard]] SemiconductorPoisson1DResult solve_semiconductor_poisson_1d(
    const SemiconductorPoisson1DProblem& problem,
    const SemiconductorPoisson1DOptions& options = {});
// Adaptive mathematical homotopy to the full equilibrium problem. Doping
// follows sinh(lambda*asinh(N/(2*n_i))) in normalized units, prescribed
// electrostatic Dirichlet potentials are multiplied by lambda. Neutral
// endpoint conventions are preserved per stage. Not physical time or bias.
struct SemiconductorPoissonContinuation1DOptions {
    SemiconductorPoisson1DOptions stage_newton{};
    double initial_fraction_step{0.25};
    double minimum_fraction_step{1e-4};
    double step_growth{1.5};
    std::size_t max_stage_attempts{128};
    std::size_t max_total_newton_iterations{500};
};
struct SemiconductorPoissonContinuationStage1D {
    double attempted_fraction{};
    bool accepted{};
    std::size_t newton_iterations{};
    std::size_t line_search_backtracks{};
    double normalized_residual{};
};
enum class SemiconductorContinuationStopReason1D {
    TargetSatisfied, StageAttemptLimit, NewtonBudgetExhausted,
    MinimumStepReached, FractionStagnation
};
struct SemiconductorPoissonContinuation1DResult {
    // Only when converged=true and fraction=1 does this solve the requested
    // target problem. Otherwise the field is the last accepted intermediate
    // homotopy problem, NOT an approximate certified target solution.
    SemiconductorPoisson1DResult last_accepted_solution;
    double reached_fraction{};
    bool converged{};
    std::size_t total_newton_iterations{};
    std::size_t total_line_search_backtracks{};
    std::vector<SemiconductorPoissonContinuationStage1D> stages;
    SemiconductorContinuationStopReason1D stop_reason{
        SemiconductorContinuationStopReason1D::StageAttemptLimit};
};
[[nodiscard]] SemiconductorPoissonContinuation1DResult
solve_semiconductor_poisson_continuation_1d(
    const SemiconductorPoisson1DProblem& problem,
    const SemiconductorPoissonContinuation1DOptions& options = {});

} // namespace toxal::physics
