#pragma once

#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <array>

namespace toxal::model {

// Columns are the local material axes expressed in global coordinates.
// Rows are in global x/y/z order. Use full precision for a proper rotation.
using MaterialAxes3D = std::array<std::array<double,3>,3>;

// Return K_global(T) = R K_local(T) R^T. The original capacity is unchanged.
// Reject nonfinite, nonorthonormal or left-handed axes when binding material.
[[nodiscard]] fem::NonlinearHeatMaterial3D orient_thermal_material_3d(
    fem::NonlinearHeatMaterial3D material, const MaterialAxes3D& axes);

} // namespace toxal::model
