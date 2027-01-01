#pragma once
#include "toxal/physics/optical_log_stack.hpp"
namespace toxal::optics {
struct LogFrequencySensitivity {
    Complex reflection_derivative;
    double reflectance_derivative;
    double log_transmittance_derivative;
    double transmission_phase_derivative; // local unwrapped phase
};
// Analytic d/d(log angular frequency) at fixed physical widths and fixed
// real exterior indices. index_slopes contains dn_j/d(log omega) supplied
// by the caller; empty denotes nondispersive layers. These are local
// declared material slopes, not an inferred or validated dispersion model.
// The analytic extension gives directional derivatives at passive-domain
// boundaries. Same passive scalar phase-resolution policy as log stack.
[[nodiscard]] LogFrequencySensitivity normal_log_frequency_sensitivity(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const Layer> layers,std::span<const Complex> index_slopes={});
}
