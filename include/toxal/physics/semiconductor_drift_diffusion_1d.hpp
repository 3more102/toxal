#pragma once
#include "toxal/physics/semiconductor_poisson_1d.hpp"
namespace toxal::physics {
// Educational nondegenerate steady 1D bipolar semiconductor, uniform mesh,
// fully ionized doping, constant mobilities/temperature/epsilon, no generation
// or recombination. Ideal neutral Ohmic contacts: carrier densities fixed by
// local doping, electrode potential = equilibrium neutral potential + bias.
struct SemiconductorDriftDiffusion1DProblem {
    double length_m{},relative_permittivity{},temperature_K{},intrinsic_density_per_m3{};
    double electron_mobility_m2_Vs{},hole_mobility_m2_Vs{};
    std::vector<double> net_doping_per_m3;
    double left_bias_V{},right_bias_V{};
};
struct SemiconductorDriftDiffusion1DOptions {
    std::size_t max_gummel_iterations{100},max_poisson_iterations{40},max_backtracks{40};
    double relative_tolerance{1e-9};
};
enum class SemiconductorTransportStopReason1D {
    TargetSatisfied, EquilibriumFailure, IterationLimit, PoissonFailure,
    LineSearchStagnation, CarrierRange, ConservationFailure
};
struct SemiconductorDriftDiffusion1DResult {
    bool converged{};
    SemiconductorTransportStopReason1D stop_reason{SemiconductorTransportStopReason1D::IterationLimit};
    std::size_t gummel_iterations{},poisson_iterations{},line_search_backtracks{};
    double normalized_poisson_residual{};
    double normalized_current_balance_error{};
    double normalized_charge_balance_error{};
    double thermal_voltage_V{};
    // Only populated for a converged target. No intermediate bias is
    // returned as target evidence.
    std::vector<double> coordinates_m,potential_V,electron_density_per_m3,hole_density_per_m3;
    std::vector<double> face_electric_field_V_per_m,face_electron_current_A_m2,face_hole_current_A_m2;
    double electron_current_A_m2{},hole_current_A_m2{},total_current_A_m2{};
    // Absolute face-current deviation from the globally conserved SG current;
    // normalized gate uses opposing carrier-flux scale to avoid equilibrium
    // cancellation falsely appearing as a large relative current defect.
    double maximum_electron_current_deviation_A_m2{},maximum_hole_current_deviation_A_m2{};
    double left_terminal_charge_C_m2{},right_terminal_charge_C_m2{},charge_balance_defect_C_m2{};
};
// Constant-current Scharfetter-Gummel transport using positive Slotboom
// interpolation, coupled to a damped nonlinear Poisson/Gummel iteration.
// Supports |phi/V_T| and normalized log-carrier densities <=80,
// |contact bias/V_T|<=20. Invalid input throws; failed valid target returns
// explicit nonconvergence and empty fields. Not production TCAD.
[[nodiscard]] SemiconductorDriftDiffusion1DResult solve_semiconductor_drift_diffusion_1d(
    const SemiconductorDriftDiffusion1DProblem& problem,
    const SemiconductorDriftDiffusion1DOptions& options={});
}
