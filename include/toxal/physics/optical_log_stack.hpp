#pragma once
#include "toxal/physics/optics.hpp"
namespace toxal::optics {
// Log-domain normal power for the declared passive stack. log_transmittance
// is natural log (not dB), and phase is principal tangential E transmission
// phase in radians. Neither is reconstructed from a possibly underflowed t.
struct LogStackResult {
    Complex reflection;
    double reflectance;
    double log_transmittance;
    double transmission_phase_rad;
    double transmittance; // may underflow, unlike log_transmittance
};
// Normal incidence, real positive exterior indices, passive nonzero interior
// indices, nonmagnetic. Reject real layer phases >1e8 rad (phase resolution
// boundary), invalid inputs and unrepresentable nonfinite results.
[[nodiscard]] LogStackResult normal_incidence_log_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const Layer> layers);
}
