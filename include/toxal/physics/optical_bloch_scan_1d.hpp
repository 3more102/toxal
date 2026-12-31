#pragma once
#include "toxal/physics/optical_bloch_1d.hpp"
#include <cstddef>
#include <optional>
#include <vector>
namespace toxal::optics {
enum class BlochIntervalClass1D { propagating, positive_gap, negative_gap, unresolved };
enum class BlochIntervalReason1D { screened, width_limit, evaluation_limit, floating_point_limit };
struct BlochScanOptions1D {
    double maximum_unresolved_log_width{1e-7};
    double edge_tolerance{1e-12};
    std::size_t maximum_evaluations{20000};
};
struct BlochScanSample1D {
    double wavelength_m;
    std::optional<BlochSlope1D> result; // absent on unsupported numerical range
};
struct BlochScanInterval1D {
    double lower_wavelength_m, upper_wavelength_m;
    BlochIntervalClass1D classification;
    BlochIntervalReason1D reason;
    // Estimated enclosure of D across the entire interval, if representable.
    // Analytic derivative bounds + native non-certified roundoff diagnostic.
    std::optional<double> estimated_lower_trace, estimated_upper_trace;
};
struct BlochEdgeBracket1D {
    double lower_wavelength_m, upper_wavelength_m;
    int target_trace_sign; // +/-1
    bool lower_is_gap;
};
struct BlochScan1D {
    std::vector<BlochScanSample1D> samples; // sorted unique wavelength
    std::vector<BlochScanInterval1D> intervals; // contiguous complete coverage
    std::vector<BlochEdgeBracket1D> edge_brackets; // observed crossing, not unique root
    std::size_t evaluation_count;
    double unresolved_log_width;
};
// Scan declared fixed, lossless scalar positive-index layers. Wide intervals
// split first. Entire intervals are screened with analytic first/second
// derivative bounds and diagnostic numerical error. Unresolved coverage is
// reported, not silently labeled. Not interval-certified or all-gap guarantee.
[[nodiscard]] BlochScan1D scan_optical_bloch_1d(
    double lower_wavelength_m, double upper_wavelength_m,
    std::span<const BlochLayer1D> layers,
    const BlochScanOptions1D& options = {});
}
