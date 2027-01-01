#pragma once
#include "toxal/physics/optical_log_stack.hpp"
#include <vector>
namespace toxal::optics {
// Hermitian 2x2 matrix for power-normalized incident amplitudes a_L,a_R.
// Absorbed fraction/incident reference power = left*|a_L|²+right*|a_R|²
// + 2 Re(conj(a_L)*cross*a_R). A numerical Gram matrix, not an interval proof.
struct CoherentAbsorptionMatrix {
    double left,right;
    Complex cross;
};
struct CoherentAbsorptionResult {
    LogStackResult left_response,right_response;
    std::vector<CoherentAbsorptionMatrix> layers; // original left-to-right order
    CoherentAbsorptionMatrix total;
    double min_absorption,max_absorption; // unit-total incident power channels
    double reciprocity_residual; // |t_L,norm - t_R,norm|
    double scattering_ledger_residual; // max entry discrepancy vs I-S^*S
};
// Normal incidence, passive scalar nonmagnetic stack with real positive
// exterior indices. Positive absorption Gram via independent field integral,
// including coherent cross terms and stable QR channel estimates.
// Same domain as normal_incidence_log_stack; linear tiny values can underflow.
[[nodiscard]] CoherentAbsorptionResult normal_incidence_coherent_absorption(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const Layer> layers);
}
