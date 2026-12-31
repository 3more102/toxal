#pragma once
#include "toxal/physics/optical_lorentz_fdtd_1d.hpp"
#include <array>
namespace toxal::optics {
enum class LocalLorentzRegime1D { Nondispersive, Underdamped, Critical, Overdamped };
struct LocalLorentzExactOptions1D {
    // Bound the oscillatory trigonometric argument; a beyond-limit call
    // declines to publish a propagated state. No phase-error certification.
    double maximum_phase_argument{1e8};
};
struct LocalLorentzExactResult1D {
    bool computed{};
    LocalLorentzRegime1D regime{};
    double electric{},polarization{},scaled_polarization_velocity{};
    double displacement{},relative_displacement_drift{};
    double initial_centered_energy{},final_centered_energy{}; // internal propagated state
    double returned_centered_energy{},returned_energy_relative_error{};
    // Row-major exponential on (sqrt(alpha)*(P-Peq), v).
    std::array<double,4> centered_propagator{};
    double minimum_energy_factor{},maximum_energy_factor{};
    double centered_energy_ratio{},phase_argument{};
    bool numerical_envelope_pass{};
};
// Exact continuous *local* homogeneous damped oscillator evolution at fixed
// displacement D=epsilon_inf*E+P, no curl/source (spatially uniform mode).
// Energy envelope is a numerical singular-value diagnostic for the centered
// 2x2 propagator, not a physical certificate or a full-wave FDTD step.
// Energy divided by epsilon0 per unit volume, not an integrated grid ledger.
[[nodiscard]] LocalLorentzExactResult1D advance_local_lorentz_fixed_displacement_1d(
    const LorentzDielectric1D&,double dt_s,double electric,double polarization,
    double scaled_polarization_velocity,const LocalLorentzExactOptions1D& = {});
}
