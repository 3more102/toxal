#pragma once
#include "toxal/physics/optical_log_stack.hpp"
namespace toxal::optics {
// Local derivative with respect to u=k0*d of one selected layer; the
// wavelength, index, exterior indices, and all other widths remain fixed.
// For d=0 this is the derivative of the analytic extension (right derivative
// of the passive nonnegative-width domain). Multiply by k0 for d/dd in SI.
struct LogThicknessSensitivity {
    Complex reflection_derivative;
    double reflectance_derivative;
    double log_transmittance_derivative;
    double transmission_phase_derivative; // local unwrapped phase, radians/u
};
// Analytic tangent propagation, no finite difference and no dependence on
// representability of ordinary t or T. Same passive scalar model/resolution
// domain as normal_incidence_log_stack; numerical, not interval-certified.
[[nodiscard]] LogThicknessSensitivity normal_log_thickness_sensitivity(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const Layer> layers,std::size_t layer_index);
}
