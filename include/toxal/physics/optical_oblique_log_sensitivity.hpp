#pragma once
#include "toxal/physics/optical_oblique_log_stack.hpp"
namespace toxal::optics {
struct ObliqueLogThicknessSensitivity {
    Complex reflection_derivative;
    double reflectance_derivative;
    double log_transmittance_derivative; // defined only for propagating exit
    double log_tangential_amplitude_derivative; // undefined for exact critical TM
    double transmission_phase_derivative; // local unwrapped phase of tangential E
    bool log_power_defined;
    bool tangential_phase_defined;
    ExitWaveKind exit_kind;
};
// d/du for selected layer u=k0*d, at fixed wavelength, n, exterior media,
// conserved normalized tangential wavevector s and polarization.
// Undefined derivative fields have zero sentinel and matching false flag;
// zero-width selected layer gives analytic right derivative.
[[nodiscard]] ObliqueLogThicknessSensitivity oblique_log_thickness_sensitivity(
    double wavelength_m,double incident_index,double exit_index,double tangential_index,
    Polarization polarization,std::span<const Layer> layers,std::size_t layer_index);
}
