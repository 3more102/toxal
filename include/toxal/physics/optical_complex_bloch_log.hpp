#pragma once
#include "toxal/physics/optics.hpp"
#include <optional>
namespace toxal::optics {
enum class ComplexBlochStatus { Decaying, NeutralFolded, EdgeNeighborhood, TraceUnresolved, BranchUnresolved };
struct ComplexBlochLogResult {
    double period_m{};
    ComplexBlochStatus status{ComplexBlochStatus::TraceUnresolved};
    std::optional<Complex> half_trace; // only finite representable estimate
    double log_abs_half_trace; // -inf for computed zero
    double half_trace_phase_rad;
    double log_trace_roundoff_diagnostic; // heuristic, not interval bound
    std::optional<double> attenuation_per_period;
    std::optional<double> multiplier_phase_rad; // principal decaying phase; neutral folded positive
};
// Passive isotropic nonmagnetic scalar normal-incidence periodic cell.
// Decaying multiplier solves lambda+1/lambda=2D, D=half trace of the
// determinant-one cell transfer. Complex absorbing cells are supported;
// no group-velocity or propagating/stop-band interpretation for lossy cells.
// Explicit abstention near unresolved trace/branch and lossless edges.
[[nodiscard]] ComplexBlochLogResult solve_optical_complex_bloch_log(
    double wavelength_m,std::span<const Layer> layers,double edge_tolerance=1e-12);
}
