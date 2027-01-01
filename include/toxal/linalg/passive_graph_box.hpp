#pragma once
#include "toxal/linalg/passive_graph_kron.hpp"
namespace toxal::linalg {
struct GraphBoxInterval {double low{},high{};};
struct GraphBoxLink {std::size_t a{},b{};GraphBoxInterval conductance;};
enum class GraphBoxStatus { Certified,Ungrounded,WorkBudget,FactorUnavailable,BarrierUnavailable,WitnessRejected,Unrepresentable };
struct GraphBoxOptions {
 KronOptions factor;
 std::size_t maximum_verification_work{10000000},maximum_attempts{12};
};
struct GraphBoxResult {
 GraphBoxStatus status{GraphBoxStatus::WitnessRejected};
 std::vector<double> lower,upper;
 std::size_t verification_work{},attempts{},factor_work{};
 std::size_t failing_row{static_cast<std::size_t>(-1)};
};
// Exact-in-binary64-input sign verification for every simultaneous parameter
// choice in a grounded passive steady graph box. Zero lower edges allowed
// only if every component of mandatory positive edges has a mandatory sink.
[[nodiscard]] GraphBoxResult verify_passive_graph_box(
 std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,std::span<const double> lower,
 std::span<const double> upper,std::size_t maximum_work=10000000);
// Propose an enclosure using nominal and positive barrier solves, then exact
// verification. Failure to find a certificate is not evidence of infeasibility.
[[nodiscard]] GraphBoxResult enclose_passive_graph_box(
 std::span<const GraphBoxInterval> sink,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,const GraphBoxOptions& options={});
}
