#pragma once
#include "toxal/physics/optics.hpp"
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::optics {
struct TransparentStackGradient {
    Complex reflection;
    double reflectance;
    // Derivative wrt dimensionless thickness x=d/length_scale_m.
    std::vector<double> reflectance_gradient;
};
// Real positive, nondispersive dielectric indices, normal incidence
// in real positive exterior media; zero-width layer limits included.
[[nodiscard]] TransparentStackGradient
normal_transparent_stack_thickness_gradient(double wavelength_m,
    double incident_index,double exit_index,std::span<const double> indices,
    std::span<const double> thickness_m,double length_scale_m);

struct StackDesignBand {
    double incident_index{1},exit_index{1};
    double length_scale_m{};
    std::vector<double> indices;
    std::vector<double> wavelengths_m;
    std::vector<double> weights; // empty = equal weights; otherwise nonnegative
    std::vector<double> min_thickness_m,max_thickness_m;
};
struct StackDesignObjective {
    double weighted_mean_reflectance;
    std::vector<double> gradient; // dimensionless thickness derivatives
};
[[nodiscard]] StackDesignObjective evaluate_stack_design(
    const StackDesignBand&,std::span<const double> thickness_m);
enum class StackDesignStatus { projected_stationary, iteration_limit, line_search_failed };
struct StackDesignOptions {
    std::size_t max_iterations{300},max_backtracks{40};
    double projected_gradient_tolerance{1e-8};
    double initial_step{.1};
    double max_step{10.};
    double armijo{1e-4};
};
struct StackDesignIteration {
    std::size_t accepted_iteration{};
    double objective,projected_gradient_inf,accepted_step;
    double accepted_directional_derivative; // gradient dot projected step
    std::size_t objective_evaluations;
};
struct StackDesignResult {
    std::vector<double> thickness_m;
    StackDesignStatus status;
    StackDesignObjective objective;
    std::vector<StackDesignIteration> history;
    std::size_t objective_evaluations;
};
// Local bound-constrained projected-gradient optimization with monotonic
// Armijo line search. Requires feasible initial thicknesses and finite
// bounds. No global optimum, material/angle/dispersion or fabrication claim.
[[nodiscard]] StackDesignResult optimize_transparent_stack(
    const StackDesignBand&,std::span<const double> initial_thickness_m,
    const StackDesignOptions& options = {});
}
