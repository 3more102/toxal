#pragma once
#include "toxal/physics/thermal_reduced_basis_3d.hpp"
#include <optional>
#include <string>

namespace toxal::physics {
enum class ThermalDiscreteCertificateStatus3D { WithinTolerance, AboveTolerance, Unavailable };
struct ThermalDiscreteErrorBounds3D {
    double coercivity_lower_W_per_K{}; // lower Euclidean eigenvalue bound
    double residual_upper_W{};         // upper exact discrete free residual 2-norm
    double l2_temperature_error_upper_K{};
    double energy_error_upper_sqrt_W_K{};
    std::size_t graph_edges{};
};
struct ThermalDiscreteCertificate3D {
    ThermalDiscreteCertificateStatus3D status{ThermalDiscreteCertificateStatus3D::Unavailable};
    // Absent when the floating-point enclosure or anchor graph is unavailable.
    std::optional<ThermalDiscreteErrorBounds3D> bounds;
    std::string diagnostic;
};
// Rigorous conservative error bound for the exact-real P1 discrete problem
// with binary64 mesh coordinates and the rounded combined cell coefficients
// returned by make_affine_thermal_rise_problem_3d. Trial must have exactly
// zero rise at fixed nodes. This optional audit uses outward-rounded
// intervals under supported IEEE round-to-nearest arithmetic; fails closed
// if enclosure, representability, or anchored connectivity is unavailable.
// Not a continuum discretization error bound or physical/device certificate.
[[nodiscard]] ThermalDiscreteCertificate3D certify_thermal_trial_3d(
    const ThermalAffineCoupon3D& coupon,const ThermalAffineParameters3D& parameters,
    std::span<const double> trial_temperature_rise_K,double maximum_l2_error_K);
struct ThermalUncertaintyInterval3D {double lower{},upper{};};
struct ThermalConductivityBoxOptions3D {
    linalg::SolverOptions endpoint_solver{};
    double maximum_leaf_width_K{.01};
    std::size_t maximum_leaves{64},maximum_native_solves{256};
    bool retain_endpoint_coefficients{};
    std::size_t maximum_retained_coefficients{2000000};
};
enum class ThermalConductivityBoxStatus3D {
    LeafWidthsMet,SolveBudget,LeafBudget,ResolutionLimit,EndpointUnavailable,Unavailable
};
struct ThermalConductivityEndpoint3D {
    std::vector<double> parameter_corner;
    bool lower_conductivity{};
    // Outward coefficient envelope (optional evidence).
    std::vector<double> conductivity_W_m_K;
    ThermalUncertaintyInterval3D compliance_W_K,dual_compliance_K_W,functional_K;
    double primal_error_upper_K{},dual_error_upper_K_W{};
};
struct ThermalConductivityLeaf3D {
    std::size_t id{},depth{},low_endpoint{},high_endpoint{};
    std::vector<double> lower_parameters,upper_parameters;
    ThermalUncertaintyInterval3D compliance_W_K,functional_K;
};
struct ThermalConductivitySplit3D {
    std::size_t parent{},left{},right{},axis{};
    double midpoint{};
};
struct ThermalConductivityBoxResult3D {
    ThermalConductivityBoxStatus3D status{ThermalConductivityBoxStatus3D::Unavailable};
    std::vector<ThermalConductivityEndpoint3D> endpoints;
    std::vector<ThermalConductivityLeaf3D> leaves;
    std::vector<ThermalConductivitySplit3D> splits;
    std::optional<ThermalUncertaintyInterval3D> compliance_W_K,functional_K;
    std::size_t native_solve_attempts{},endpoint_cache_hits{};
    double maximum_leaf_width_K{};
    std::string diagnostic;
};
// Fixed native rounded source parameters; nonnegative conductivity-mode
// fields, continuous real coefficient-weight box within coupon bounds.
// Outward rounded physical cell coefficient corners enclose the exact
// affine sum (not a claim that rounded parametric solves themselves are
// exact). On fixed anchored discrete P1 operators use inverse Loewner
// order and Cauchy bound on the inverse difference for any finite signed
// dimensionless nodal functional w^T T. Native primary and adjoint solves
// are separately enclosed by exact-real outward residual/coercivity audit.
// Partition the widest leaf by longest root-normalized parameter span,
// retaining an exhaustive disjoint-interior cover on all budget stops.
// No continuum, device, or general nonlinear/material uncertainty claim.
[[nodiscard]] ThermalConductivityBoxResult3D enclose_thermal_conductivity_box_3d(
    const ThermalAffineCoupon3D&,std::span<const double> fixed_source_weights,
    std::span<const double> nodal_functional_weights,
    std::span<const double> lower_conductivity_weights,std::span<const double> upper_conductivity_weights,
    const ThermalConductivityBoxOptions3D& ={});
} // namespace toxal::physics
