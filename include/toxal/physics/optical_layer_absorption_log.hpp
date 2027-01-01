#pragma once
#include "toxal/physics/optical_log_stack.hpp"
#include <vector>
namespace toxal::optics {
struct LayerAbsorptionLog {
    double absorbed_fraction; // may underflow despite finite log
    double log_absorbed_fraction; // -inf only if exact zero in declared model
};
struct LayerAbsorptionProfile {
    LogStackResult response;
    std::vector<LayerAbsorptionLog> layers; // input order
    double summed_absorption;
    double power_balance_residual; // 1 - R - T - sum A, not forced to zero
};
// Analytic positive layer integral at normal incidence, nonmagnetic isotropic
// passive scalar model. No subtraction of adjacent fluxes to obtain A.
// Uses the same resolution/range policy as normal_incidence_log_stack;
// throws for unresolved finite arithmetic or failed power ledger.
[[nodiscard]] LayerAbsorptionProfile normal_incidence_layer_absorption_log(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const Layer> layers);
}
