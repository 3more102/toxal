#pragma once
#include "toxal/linalg/passive_graph_box.hpp"
#include "toxal/linalg/passive_graph_nonlinear.hpp"
namespace toxal::linalg {
struct ThresholdSinkBox {GraphBoxInterval baseline,activated,threshold;};
enum class NonlinearBoxStatus { Certified,Ungrounded,WorkBudget,AnchorUnavailable,BarrierUnavailable,WitnessRejected,Unrepresentable };
struct NonlinearBoxOptions {
 NonlinearGraphOptions anchors;
 std::size_t maximum_attempts{12},maximum_total_factor_work{100000000},
 maximum_inner_verification_work{10000000},maximum_outer_verification_work{10000000};
};
struct NonlinearBoxResult {
 NonlinearBoxStatus status{NonlinearBoxStatus::WitnessRejected};
 std::vector<double> lower,upper;
 std::size_t anchor_solves{},attempts{},factor_work{},inner_verification_work{},outer_verification_work{};
 double maximum_width{};
};
// Exact simultaneous parameter box certificate for threshold-sink nonlinear
// graph. Lower-baseline conductances must guarantee grounded components.
// Binary64 row signs enclose unique real roots for every declared parameter
// vector, not a calibrated physical or continuum system.
[[nodiscard]] NonlinearBoxResult verify_nonlinear_graph_box(
 std::span<const ThresholdSinkBox> sinks,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,std::span<const double> lower,
 std::span<const double> upper,std::size_t maximum_work=10000000);
// Endpoint anchor proposals and asymmetric positive-barrier inflation;
// the exact verifier is the sole authority for accepting a bound.
[[nodiscard]] NonlinearBoxResult enclose_nonlinear_graph_box(
 std::span<const ThresholdSinkBox> sinks,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,const NonlinearBoxOptions& options={});
}
