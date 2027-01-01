#pragma once
#include "toxal/linalg/nonlinear_graph_time_residual.hpp"
namespace toxal::linalg {
struct AffineEndpointLine { long double left{},right{}; };
struct AffineEnvelopeIntegral {
    TimeResidualStatus status{TimeResidualStatus::ArithmeticRange};
    long double integral{},trapezoid{};
    std::size_t active_segments{};
};
// Integral over t in [0,1] of max_i |left_i + (right_i-left_i)*t|.
// Construct the upper hull of all positive and negative affine lines,
// then integrate each active segment. O(n log n) arithmetic.
// This is exact in real arithmetic; implemented using ordinary long-double
// arithmetic, not an outward-rounded interval certificate.
[[nodiscard]] AffineEnvelopeIntegral integrate_absolute_affine_envelope(
    std::span<const AffineEndpointLine> rows,std::size_t maximum_lines=1000000);
struct NonlinearTimeEnvelopeStep {
    std::size_t affine_intervals{},active_segments{};
    long double envelope_estimate{},trapezoid_estimate{},accumulated_estimate{};
};
struct NonlinearTimeEnvelopeAudit {
    TimeResidualStatus status{TimeResidualStatus::ArithmeticRange};
    std::vector<NonlinearTimeEnvelopeStep> steps;
    std::size_t row_work{};
    long double final_estimate{};
};
// Same finite passive ODE and piecewise-linear reconstruction as T11.
// Independently compute its baseline trapezoid audit, then sharper
// exact-in-real-arithmetic residual envelope integral on each hinge interval.
// Work budget counts both baseline and new rate evaluations; line budget
// bounds signed hull size per interval. No partial output on failure.
[[nodiscard]] NonlinearTimeEnvelopeAudit audit_nonlinear_graph_time_envelope(
    std::span<const double> capacity,std::span<const NonlinearTimeStep> steps,
    std::span<const double> endpoints,double initial_error=0,
    std::size_t maximum_row_work=10000000,std::size_t maximum_lines=1000000);
}
