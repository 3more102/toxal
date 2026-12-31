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
} // namespace toxal::physics
