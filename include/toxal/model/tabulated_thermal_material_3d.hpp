#pragma once

#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <iosfwd>

namespace toxal::model {

// Read one SI table with the exact version/units header, then each row as
// T_K C_J_m3_K Kxx Kyy Kzz Kxy Kxz Kyz (K entries in W/(m K)).
// Temperature is absolute and strictly increasing. Both C and each component
// of K are linearly interpolated; queries outside the measured range throw.
// Capacity secants integrate that same interpolant across any crossed knots.
// The returned material owns immutable data and can outlive the input stream.
[[nodiscard]] fem::NonlinearHeatMaterial3D read_tabulated_thermal_material_3d(
    std::istream& input);

// Opt-in experiment: acceleration for intervals crossing >=16 table knots.
// Short intervals retain the sequential arithmetic. Grouping potentially
// changes rounding on long intervals but preserves the same interpolant.
[[nodiscard]] fem::NonlinearHeatMaterial3D read_tabulated_thermal_material_3d_grouped(
    std::istream& input);

} // namespace toxal::model
