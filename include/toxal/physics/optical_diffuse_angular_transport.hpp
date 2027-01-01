#pragma once
#include "toxal/physics/optical_oblique_layer_absorption_log.hpp"
namespace toxal::optics {
enum class DiffuseAngularStatus { ConvergenceEstimate, BudgetLimit };
struct DiffuseAngularOptions {
    double relative_tolerance{1e-7};
    std::size_t maximum_evaluations{20000}; // actual angular node solves
    unsigned maximum_depth{20};
};
struct DiffuseAngularResult {
    double reflectance,transmittance,absorptance;
    double log_reflectance,log_transmittance,log_absorptance;
    double max_relative_error_indicator; // 8/16 difference, not certified
    double log_power_balance_residual;
    std::size_t evaluations,panels,rounded_grazing_nodes;
    DiffuseAngularStatus status;
};
// Azimuth-invariant uniform incident radiance over a hemisphere, weighted
// by normal incident flux: integral on x=sin²(theta) in [0,1]. One TE or TM
// polarization; average results for unpolarized illumination if desired.
// Adaptive positive Gauss-Legendre 8/16 log-domain quadrature, split at
// exterior critical angle. Retains positive layer absorption without 1-R-T.
// BudgetLimit returns latest numerical integral, no convergence claim.
[[nodiscard]] DiffuseAngularResult integrate_diffuse_optical_angular_transport(
    double wavelength_m,double incident_index,double exit_index,
    Polarization polarization,std::span<const Layer> layers,
    const DiffuseAngularOptions& options={});
}
