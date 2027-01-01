#pragma once
#include "toxal/physics/optical_layer_absorption_log.hpp"
namespace toxal::optics {
// Declared dielectric eigenpermittivities for a common fixed transverse
// circular basis e+=(x+i*y)/sqrt(2), e-=(x-i*y)/sqrt(2). Both real
// parts positive, imaginary parts nonnegative; nonmagnetic normal stack.
struct CircularDielectricLayer {Complex epsilon_plus,epsilon_minus;double thickness_m;};
struct PolarizedLogPower {
    double power,log_power;
    // normalized Stokes in same fixed laboratory x,y basis, S3=-2Im(Ex conj Ey)
    double s1,s2,s3;
    bool polarization_defined; // false for computed exactly zero field
};
struct CircularPolarizationResult {
    LogStackResult plus,minus;
    PolarizedLogPower reflection,transmission;
    double absorptance,log_absorptance;
    double power_balance_residual;
};
// Linear Jones input (Ex,Ey), finite nonzero, automatically normalized to
// unit incident normal power. Eigenchannels are coherent within each
// circular mode, no rotated axes or conversion between circular modes.
// Log-normalized output polarization remains defined after linear power
// underflow; exact zero computed field uses explicit undefined flag.
[[nodiscard]] CircularPolarizationResult normal_circular_polarization_log_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const CircularDielectricLayer> layers,Complex Ex,Complex Ey);
}
