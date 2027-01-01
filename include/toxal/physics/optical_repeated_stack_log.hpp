#pragma once
#include "toxal/physics/optical_log_stack.hpp"
#include <cstdint>
#include <optional>
namespace toxal::optics {
enum class RepeatedStackStatus { Resolved, CavityUnresolved, DiagnosticUnresolved, ArithmeticRange };
struct RepeatedStackLogResult {
    RepeatedStackStatus status{RepeatedStackStatus::DiagnosticUnresolved};
    std::uint64_t repetitions{};
    std::size_t compositions{};
    // Both responses have same power-normalized transmission, same exterior
    // reference index. No response on numerical abstention.
    std::optional<LogStackResult> left,right;
    double reflection_roundoff_diagnostic{};
    double log_amplitude_phase_roundoff_diagnostic{};
};
// Repeated coherent cell with same real exterior reference index at both
// ports; adjacent cells are coherent and have no inserted spacer. Binary
// scattering composition, O(log repetitions) after the base solve.
// Positive repetitions; passive scalar normal-incidence model. Heuristic
// diagnostics explicitly withhold near-singular feedback or accumulated
// phase/reflection uncertainty; not certified numerical error bounds.
[[nodiscard]] RepeatedStackLogResult normal_incidence_repeated_stack_log(
    double wavelength_m,double reference_index,std::span<const Layer> cell,
    std::uint64_t repetitions);
}
