#pragma once

#include "toxal/fem/nonlinear_heat_step_3d.hpp"

namespace toxal::fem::detail {

// Use an already-accepted field without copying the immutable problem just to
// replace its initial temperatures. Neither argument is retained by the trial.
[[nodiscard]] NonlinearHeatAdaptiveTrial3D try_adaptive_nonlinear_heat_from_field_3d(
    const TransientHeat3DProblem& problem, const std::vector<double>& old,
    const NonlinearHeatMaterial3D& material, double tolerance,
    const NonlinearHeatStep3DOptions& options);

} // namespace toxal::fem::detail
