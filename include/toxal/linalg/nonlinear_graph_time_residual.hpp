#pragma once
#include "toxal/linalg/passive_graph_nonlinear_schedule.hpp"
namespace toxal::linalg {
struct NonlinearTimeStep {
    double duration{};
    std::vector<double> source;
    std::vector<ThresholdSink> sinks;
    std::vector<PassiveGraphLink> links;
};
enum class TimeResidualStatus { Available, WorkBudget, ArithmeticRange };
struct NonlinearTimeResidualStep {
    std::size_t intervals{};
    long double supremum_rate{}, rectangle_estimate{}, trapezoid_estimate{};
    long double accumulated_error_estimate{};
};
struct NonlinearTimeResidualAudit {
    TimeResidualStatus status{TimeResidualStatus::ArithmeticRange};
    std::vector<NonlinearTimeResidualStep> steps;
    std::size_t row_work{};
    long double final_error_estimate{};
};
// Fixed positive capacity C, stepwise constant passive graph/forcing; supplied
// piecewise linear state joining all endpoint vectors (nodes fastest).
// In exact arithmetic, the infinity-norm residual rate gives a comparison
// bound on the continuous ODE reconstruction error. Each threshold crossing
// splits the interval into affine residual segments, where the max absolute
// rate is convex; trapezoids bound its integral. Implemented diagnostics
// use ordinary long-double arithmetic, NOT outward-rounded certificates.
// Invalid input throws. Range/work failures withhold all partial estimates.
[[nodiscard]] NonlinearTimeResidualAudit audit_nonlinear_graph_time_residual(
    std::span<const double> capacity,std::span<const NonlinearTimeStep> steps,
    std::span<const double> endpoints,double initial_error=0,
    std::size_t maximum_row_work=10000000);
}
