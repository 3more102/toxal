#pragma once
#include <optional>
#include <span>

namespace toxal::optics {
// Lossless scalar normal-incidence periodic dielectric unit cell.
// Isotropic nonmagnetic materials with real positive refractive index.
struct BlochLayer1D {
    double refractive_index;
    double thickness_m;
};
enum class BlochBand1D { propagating, stop_band, edge_neighborhood, unresolved };
struct BlochDispersion1D {
    double period_m;
    BlochBand1D band;
    // Finite double value only if representable. Logarithmic magnitude remains
    // available for high contrast/long unit-cell stress tests; log(0)=-inf.
    std::optional<double> half_trace;
    double log_abs_half_trace;
    int trace_sign;
    // Decaying Bloch branch: phase in [0,pi], attenuation per unit cell >=0.
    // Both are absent when the numerical trace cannot resolve the class.
    std::optional<double> phase_rad;
    std::optional<double> attenuation_per_period;
    // Diagnostic estimate (not an interval-certified error bound).
    double log_trace_roundoff_estimate;
};
// Zero-width layers ignored; positive total period required.
// edge_tolerance is an absolute half-trace neighborhood, not a physical band
// width. Unresolved means do not infer a band class from this calculation.
[[nodiscard]] BlochDispersion1D solve_optical_bloch_1d(
    double wavelength_m, std::span<const BlochLayer1D> layers,
    double edge_tolerance=1e-12);
struct BlochSlope1D {
    BlochDispersion1D dispersion;
    // Natural log wavelength derivative of the discriminant D=trace(M)/2.
    // Optional signed value only when finite and the derivative uncertainty
    // diagnostic is at most 1e-8 relative to its magnitude.
    std::optional<double> d_half_trace_d_log_wavelength;
    // Folded phase derivative, and signed c*d(K)/d(omega) for K=phase/period.
    // Only for resolved propagating bands, away from ill-conditioned edges.
    std::optional<double> d_folded_phase_d_log_wavelength;
    std::optional<double> folded_group_index;
    // Log magnitude of the derivative uncertainty estimate (not a proof).
    double log_derivative_roundoff_estimate;
};
// Layer indices/thicknesses fixed: nondispersive dielectric sensitivity only.
// No phase unwrapping, material group dispersion or tangent-edge inference.
[[nodiscard]] BlochSlope1D solve_optical_bloch_slope_1d(
    double wavelength_m, std::span<const BlochLayer1D> layers,
    double edge_tolerance=1e-12);
}
