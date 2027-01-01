#pragma once
#include "toxal/physics/optics.hpp"
#include <variant>
#include <vector>
namespace toxal::optics {
// Coherent optical block with real positive exterior indices. Adjacent
// blocks exchange intensities, not phase. Empty layers is a sharp interface.
struct CoherentIntensitySection {double left_index,right_index;std::vector<Layer> layers;};
// Phase-randomized homogeneous propagation in matching real index. Optical
// depth is the nonnegative dimensionless intensity Beer-Lambert exponent;
// it is independently declared, not inferred from complex permittivity.
struct IncoherentBulkSection {double index,optical_depth;};
using IncoherentSection=std::variant<CoherentIntensitySection,IncoherentBulkSection>;
struct IntensityDirection {
    double reflectance,transmittance,absorptance;
    double log_reflectance,log_transmittance,log_absorptance; // -inf for model zero
};
struct IncoherentTransportResult {
    IntensityDirection left,right;
    double maximum_log_power_balance_residual;
    double log_transmission_reciprocity_residual;
};
// Real-index ports must match exactly at each connection. Nonempty sections
// and finite positive wavelength required. Intensity adding includes all
// multiple incoherent reflections; no phase interference between sections.
// Log-domain complement arithmetic avoids false singularity for almost
// perfectly reflecting finite interfaces. Linear tiny values may underflow.
[[nodiscard]] IncoherentTransportResult solve_incoherent_optical_transport(
    double wavelength_m,std::span<const IncoherentSection> sections);
}
