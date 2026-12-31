#pragma once

#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <iosfwd>
#include <functional>
#include <optional>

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

// Local derivatives of the existing piecewise-linear material law.
// Components use SI per kelvin; derivative tensors need not be SPD.
struct ThermalMaterialDerivative3D {
    double capacity_per_kelvin{};
    fem::SymmetricTensor3D conductivity_per_kelvin{};
};

struct ThermalMaterialPointSensitivity3D {
    double capacity{}; // dH/dT, J/(m^3 K)
    fem::SymmetricTensor3D conductivity{}; // W/(m K)
    std::optional<ThermalMaterialDerivative3D> below;
    std::optional<ThermalMaterialDerivative3D> above;
};

struct TabulatedThermalMaterialSensitivity3D {
    fem::NonlinearHeatMaterial3D material;
    std::function<ThermalMaterialPointSensitivity3D(double)> sensitivity;
};

// Both callbacks own the same immutable validated table. At an interior knot
// return the distinct one-sided slopes, at a table endpoint only the inward
// slope. Outside the range throws; unrepresentable slopes throw overflow_error.
// Uses the declared interpolation, not a finite-difference approximation.
[[nodiscard]] TabulatedThermalMaterialSensitivity3D
read_tabulated_thermal_material_3d_with_sensitivity(std::istream& input,
                                                    bool grouped=false);

} // namespace toxal::model
