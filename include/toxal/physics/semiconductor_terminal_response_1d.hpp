#pragma once
#include "toxal/physics/semiconductor_poisson_1d.hpp"
#include <array>
#include <vector>

namespace toxal::physics {

struct SemiconductorTerminalResponse1DResult {
    SemiconductorPoisson1DResult equilibrium;
    // Left and right electrode charge per area [C/m^2], positive when
    // the electrode's outward normal displacement into the semiconductor
    // is positive. First-edge flux values are supplied separately.
    std::array<double,2> terminal_charge_C_m2{};
    std::array<double,2> edge_terminal_charge_C_m2{};
    // Electrostatic differential capacitance per area [F/m^2]:
    // row electrode, column independently perturbed Dirichlet potential.
    // Fixed doping, temperature, intrinsic density and common Fermi reference.
    std::array<std::array<double,2>,2> capacitance_F_m2{};
    std::array<std::array<double,2>,2> edge_capacitance_F_m2{};
    std::vector<std::array<double,2>> potential_sensitivity; // d phi_i / d V_j
    std::vector<std::array<double,2>> charge_density_sensitivity_F_m3; // d rho_i / d V_j
    std::array<double,2> normalized_tangent_residual{};
    double charge_balance_defect_C_m2{}; // terminal sum + trapezoidal volume charge
    std::array<double,2> derivative_balance_defect_F_m2{};
};
// Solve the original equilibrium Boltzmann model, then its analytic discrete
// tridiagonal Jacobian for two Dirichlet-potential tangents. Both potentials
// must be explicitly supplied; failed equilibrium or invalid/nonrepresentable
// derivatives throw. Correct electrode charge uses a half-cell boundary charge
// correction consistent with trapezoidal quadrature and discrete Gauss balance.
// This is a static equilibrium derivative per area, not AC/transport, physical
// device capacitance, or a separate quasi-Fermi bias response.
[[nodiscard]] SemiconductorTerminalResponse1DResult
solve_semiconductor_terminal_response_1d(
    const SemiconductorPoisson1DProblem& problem,
    const SemiconductorPoisson1DOptions& equilibrium_options = {});
} // namespace toxal::physics
