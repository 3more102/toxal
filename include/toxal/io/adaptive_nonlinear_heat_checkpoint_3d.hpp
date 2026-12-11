#pragma once

#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"

#include <cstdint>
#include <iosfwd>

namespace toxal::io {

// Versioned controller envelope over the existing verified thermal v2
// state. A separate CRC detects accidental corruption and mismatched
// controller/field records. The caller's case_id must identify all
// external materials, boundary callbacks and controller options.
void write_adaptive_nonlinear_heat_checkpoint_3d(
    std::ostream& output, const fem::TetrahedralMesh3D& mesh,
    const fem::NonlinearHeatControllerState3D& state, std::uint64_t case_id);

[[nodiscard]] fem::NonlinearHeatControllerState3D read_adaptive_nonlinear_heat_checkpoint_3d(
    std::istream& input, const fem::TetrahedralMesh3D& expected_mesh,
    std::uint64_t expected_case_id);

} // namespace toxal::io
