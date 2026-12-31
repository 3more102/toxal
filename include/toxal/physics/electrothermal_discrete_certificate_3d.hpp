#pragma once
#include "toxal/physics/electrothermal_reduced_basis_3d.hpp"
#include <optional>
#include <string>
namespace toxal::physics {
enum class ElectrothermalDiscreteCertificateStatus3D { WithinBothTolerances,AboveTolerance,Unavailable };
struct ElectrothermalDiscreteErrorBounds3D {
    double electrical_coercivity_lower_S{};
    double thermal_coercivity_lower_W_per_K{};
    double electrical_residual_upper_A{};
    double voltage_l2_error_upper_V{};
    double electrical_energy_error_upper_sqrt_W{};
    double trial_joule_power_upper_W{};
    double coupled_joule_cell_l1_error_upper_W{};
    double coupled_joule_free_load_l2_error_upper_W{};
    double thermal_trial_residual_upper_W{};
    double coupled_thermal_residual_upper_W{};
    double temperature_l2_error_upper_K{};
    double thermal_energy_error_upper_sqrt_W_K{};
    std::size_t graph_edges{};
};
struct ElectrothermalDiscreteCertificate3D {
    ElectrothermalDiscreteCertificateStatus3D status{ElectrothermalDiscreteCertificateStatus3D::Unavailable};
    std::optional<ElectrothermalDiscreteErrorBounds3D> bounds;
    std::string diagnostic;
};
// Conservative exact-real P1 discrete state bounds on the rounded affine
// cell coefficients and boundary values from make_affine_electrothermal_problem_3d.
// Outward binary64 intervals under supported IEEE nearest arithmetic;
// independent from reduced predictor's own status or residual. Full
// one-way DC Joule-to-thermal discrepancy included, not temperature
// feedback, continuum discretization, physical or device certification.
[[nodiscard]] ElectrothermalDiscreteCertificate3D certify_electrothermal_trial_3d(
    const ElectrothermalReducedCoupon3D&,const ElectrothermalReducedParameters3D&,
    std::span<const double> trial_voltage_V,std::span<const double> trial_temperature_rise_K,
    double maximum_voltage_l2_error_V,double maximum_temperature_l2_error_K);
// Linear temperature-rise quantity of interest: sum_i w_i T_i [K] for
// supplied finite dimensionless nodal weights. Signed/localized weights are
// permitted. The dual fields must have exactly zero constrained values.
struct ElectrothermalFunctionalDuals3D {
    std::vector<double> thermal_dual_K_per_W,electrical_dual_K_per_A;
};
struct ElectrothermalFunctionalInterval3D { double lower_K{},upper_K{}; };
struct ElectrothermalFunctionalBounds3D {
    ElectrothermalFunctionalInterval3D trial_functional,naive_state_interval,
        thermal_dual_interval,coupled_dual_interval,intersection;
    double corrected_value_K{},corrected_error_upper_K{};
    double thermal_dual_residual_upper{},electrical_dual_residual_upper{};
    double thermal_dual_remainder_upper_K{},linear_joule_remainder_upper_K{},
        quadratic_joule_remainder_upper_K{};
    // State certificate is retained as provenance, not a prerequisite
    // that state error itself satisfy an application acceptance tolerance.
    ElectrothermalDiscreteErrorBounds3D state_bounds;
};
enum class ElectrothermalFunctionalCertificateStatus3D { WithinTolerance,AboveTolerance,Unavailable };
struct ElectrothermalFunctionalCertificate3D {
    ElectrothermalFunctionalCertificateStatus3D status{ElectrothermalFunctionalCertificateStatus3D::Unavailable};
    std::optional<ElectrothermalFunctionalBounds3D> bounds;
    std::string diagnostic;
};
// Optional numerical native dual construction. Solves B z=w and
// A y=2 sum_c avg(z)_c sigma_c vol_c grad(Vtrial) dot grad(N_i).
// Duals themselves are approximations and are NOT trusted by the audit.
[[nodiscard]] ElectrothermalFunctionalDuals3D solve_electrothermal_functional_duals_3d(
    const ElectrothermalReducedCoupon3D&,const ElectrothermalReducedParameters3D&,
    std::span<const double> trial_voltage_V,std::span<const double> nodal_weights,
    const linalg::SolverOptions& electrical_options={},const linalg::SolverOptions& thermal_options={});
// Independently outward encloses the exact discrete functional at the exact
// coupled P1 solution. Two residual-corrected enclosures and a state-norm
// enclosure are intersected; arbitrary finite dual trials are admissible.
// Tolerance refers to the returned corrected value's error, NOT to the
// original primal field or to continuum/physical uncertainty.
[[nodiscard]] ElectrothermalFunctionalCertificate3D certify_electrothermal_functional_trial_3d(
    const ElectrothermalReducedCoupon3D&,const ElectrothermalReducedParameters3D&,
    std::span<const double> trial_voltage_V,std::span<const double> trial_temperature_rise_K,
    std::span<const double> nodal_weights,const ElectrothermalFunctionalDuals3D&,
    double maximum_corrected_error_K);
} // namespace toxal::physics
