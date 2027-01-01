#pragma once
#include "toxal/linalg/passive_graph_nonlinear_box.hpp"
namespace toxal::linalg {
struct NonlinearStateCut {std::size_t node{};bool raise_lower{};double value{};};
struct NonlinearTighteningOptions {
 NonlinearBoxOptions initial;
 std::size_t maximum_proposal_sweeps{512},maximum_tightening_sweeps{12},bisections_per_node{20},
 maximum_row_checks{1000000},maximum_certificate_work{10000000},maximum_cuts{100000};
 double proposal_relative_margin{1e-6};
};
enum class NonlinearTighteningStatus { Certified,Unavailable,WorkBudget,Unrepresentable };
struct NonlinearTighteningResult {
 NonlinearTighteningStatus status{NonlinearTighteningStatus::Unavailable};
 NonlinearBoxStatus initial_status{NonlinearBoxStatus::WitnessRejected};
 std::vector<double> initial_lower,initial_upper,lower,upper;
 std::vector<NonlinearStateCut> proof;
 std::size_t proposal_sweeps{},tightening_sweeps{},row_checks{},certificate_work{};
 bool rescued{},reached_limit{};
};
// Tighten an exact nonlinear box witness directly in state space. Each inward
// coordinate step preserves its worst-row sign, while all other rows improve
// monotonically. Optional robust Gauss-Seidel proposal for failed initial
// barrier; only the exact verifier authorizes a certificate.
[[nodiscard]] NonlinearTighteningResult tighten_nonlinear_graph_box(
 std::span<const ThresholdSinkBox> sinks,std::span<const GraphBoxLink> links,
 std::span<const GraphBoxInterval> source,const NonlinearTighteningOptions& options={});
}
