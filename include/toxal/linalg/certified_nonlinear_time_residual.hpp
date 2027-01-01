#pragma once
#include "toxal/linalg/certified_affine_envelope.hpp"
#include "toxal/linalg/nonlinear_graph_time_residual.hpp"
namespace toxal::linalg {
enum class CertifiedTimeStatus {
    Certified, BudgetLimited, WorkBudget, ArithmeticRange, ArithmeticUnsupported
};
struct CertifiedTimeResidualOptions {
    std::size_t maximum_steps{1024},maximum_nodes{1024},maximum_edges_per_step{65536};
    std::size_t maximum_outer_leaves{128},maximum_outer_depth{32};
    std::size_t maximum_total_rate_rows{10000000};
    // Inner envelope budget for an outer leaf with proven affine residuals.
    CertifiedEnvelopeOptions affine_options{0.,1e-9,4096,64,32};
};
struct CertifiedTimeResidualStep {
    double integral_upper{},accumulated_error_upper{};
    std::size_t affine_leaves{},ambiguous_leaves{},inner_limited_leaves{};
};
struct CertifiedTimeResidualAudit {
    CertifiedTimeStatus status{CertifiedTimeStatus::ArithmeticRange};
    std::vector<CertifiedTimeResidualStep> steps;
    double final_error_upper{};
    std::size_t rate_rows{};
};
// Certified or BudgetLimited gives a sound nonnegative upper error bound for
// the exact real finite passive ODE declared by binary64 inputs: fixed positive
// capacities, piecewise constant graph/forcing, affine state reconstruction.
// Caller must supply a valid initial infinity-norm bound. The bound covers
// reconstruction error throughout each completed time interval (no spatial/
// model/physical data error). BudgetLimited uses sound fallback rectangles
// for unresolved hinges or partial inner envelopes; it is not a target
// accuracy success. Other statuses withhold all partial results.
//
// Ordinary IEEE binary64 nearest rounding, gradual underflow, no fast-math,
// no excess precision, correctly rounded basic operations/nextafter required.
// All arithmetic generating normalized residual row intervals is outward;
// no rounded threshold crossing is assumed exact.
[[nodiscard]] CertifiedTimeResidualAudit certify_nonlinear_graph_time_residual(
    std::span<const double> capacity,std::span<const NonlinearTimeStep> steps,
    std::span<const double> endpoints,double initial_error=0,
    const CertifiedTimeResidualOptions& options={});
}
