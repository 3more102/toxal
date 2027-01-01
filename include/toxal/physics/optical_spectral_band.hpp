#pragma once
#include "toxal/physics/optical_layer_absorption_log.hpp"
namespace toxal::optics {
// Inverse vacuum wavelength (cycles/m, not rad/m), nonnegative piecewise-linear
// spectral density. Density units arbitrary; integration normalizes the exact
// trapezoidal source mass. Optical indices are held fixed across this band.
struct SpectralKnot { double inverse_wavelength, density; };
struct SpectralBandOptions {
    double relative_tolerance{1e-7};
    double maximum_initial_phase_span_rad{1.0};
    std::size_t maximum_evaluations{20000};
    unsigned maximum_depth{20};
};
enum class SpectralBandStatus { ConvergenceEstimate, BudgetLimit };
struct SpectralBandValue {
    double fraction,log_fraction;
    double conditional_mean_inverse_wavelength; // NaN for zero channel
};
struct SpectralBandResult {
    SpectralBandValue reflection,transmission;
    std::vector<SpectralBandValue> absorption;
    double log_source_mass, max_relative_error_indicator, power_balance_residual;
    std::size_t evaluations, initial_panels, final_panels;
    SpectralBandStatus status;
};
// Phase-seeded adaptive positive quadrature for finite passive scalar stack.
// Both zeroth and first spectral moments are estimated. No guarantee against
// unresolved narrow resonances; convergence is an a posteriori difference.
// Reject insufficient budget for all mandatory initial phase panels.
[[nodiscard]] SpectralBandResult integrate_optical_spectral_band(double incident_index,
    double exit_index,std::span<const Layer> layers,std::span<const SpectralKnot> spectrum,
    const SpectralBandOptions& options={});
}
