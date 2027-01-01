#pragma once
#include "toxal/physics/optical_log_stack.hpp"
namespace toxal::optics {
// Continuous linear relative-permittivity profile from left to right within
// each segment. Passive dielectric real part >0, imaginary part >=0.
struct LinearDielectricProfile {
    Complex epsilon_left,epsilon_right;
    double thickness_m;
};
enum class GradedStackMethod { MidpointSecondOrder, CommutatorFreeFourthOrder };
enum class GradedRefinementStatus { ConvergenceEstimate, BudgetLimit };
struct GradedRefinementOptions {
    std::size_t initial_subdivisions{1};
    std::size_t maximum_subdivisions{1024};
    double reflection_tolerance{1e-8};
    double log_transmittance_tolerance{1e-8};
    double phase_tolerance_rad{1e-8};
    GradedStackMethod method{GradedStackMethod::CommutatorFreeFourthOrder};
};
struct GradedRefinementResult {
    LogStackResult response;
    GradedRefinementStatus status{GradedRefinementStatus::BudgetLimit};
    std::size_t subdivisions_per_profile{};
    std::size_t evaluations{};
    double reflection_difference,log_transmittance_difference,phase_difference_rad;
};
// Fixed subdivisions per nonzero profile, no approximation of discontinuous
// inter-profile jumps. Fourth order applies to smooth linear segments;
// all effective layers remain passive.
[[nodiscard]] LogStackResult solve_graded_dielectric_log_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const LinearDielectricProfile> profiles,std::size_t subdivisions,
    GradedStackMethod method=GradedStackMethod::CommutatorFreeFourthOrder);
// Global dyadic refinement; requires two consecutive observed differences
// below all tolerances. Heuristic convergence estimate, not rigorous error
// certification. BudgetLimit retains last evaluated response explicitly.
[[nodiscard]] GradedRefinementResult refine_graded_dielectric_log_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const LinearDielectricProfile> profiles,const GradedRefinementOptions& options={});
}
