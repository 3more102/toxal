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
} // namespace toxal::physics
