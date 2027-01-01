#pragma once
#include "toxal/physics/optical_oblique_log_stack.hpp"
#include "toxal/physics/optical_layer_absorption_log.hpp"
namespace toxal::optics {
struct ObliqueLayerAbsorptionProfile {
    ObliqueLogStackResult response;
    std::vector<LayerAbsorptionLog> layers;
    double summed_absorption;
    double power_balance_residual;
};
// Positive independent per-layer normal-power absorption, including TM
// longitudinal E contribution. Direct s=k_parallel/k0, same domain as
// oblique_incidence_log_stack. -inf log A only for model-exact zero loss;
// finite log A retained on linear underflow. No interface flux subtraction.
[[nodiscard]] ObliqueLayerAbsorptionProfile oblique_incidence_layer_absorption_log(
    double wavelength_m,double incident_index,double exit_index,double tangential_index,
    Polarization polarization,std::span<const Layer> layers);
}
