#pragma once
#include "toxal/physics/optical_circular_polarization_log.hpp"
#include <optional>
namespace toxal::optics {
// Transverse linear dielectric axes rotated in the laboratory x/y plane.
// Positive-real complex dielectric eigenpermittivities, passive losses.
// Normal incidence, nonmagnetic. Different rotations mix Jones channels.
struct RotatedDielectricLayer {Complex epsilon_1,epsilon_2;double axis_angle_rad,thickness_m;};
enum class RotatedStackStatus { Resolved, EntranceUnresolved, ArithmeticRange };
struct RotatedStackResult {
    RotatedStackStatus status{RotatedStackStatus::EntranceUnresolved};
    std::optional<PolarizedLogPower> reflection,transmission;
    double entrance_condition_diagnostic{};
    double roundoff_diagnostic{};
    double unaccounted_power{}; // 1-R-T, sanity diagnostic; not independent absorption
};
// Transverse 4-component E/H transfer; each outgoing column scaled
// separately in log space. Withhold results when entrance matrix inversion
// is unreliable. Incident laboratory Jones normalized to unit normal power.
// No tilted/out-of-plane axes, circular gyrotropy or general vector Maxwell.
[[nodiscard]] RotatedStackResult normal_rotated_birefringent_log_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const RotatedDielectricLayer> layers,Complex Ex,Complex Ey);
}
