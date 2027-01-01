#pragma once
#include "toxal/linalg/passive_graph_nonlinear_box.hpp"
namespace toxal::linalg {
struct IntervalImplicitGraphStep {
 std::vector<GraphBoxInterval> mass_rate,source;
 std::vector<ThresholdSinkBox> sinks;
 std::vector<GraphBoxLink> links;
};
struct IntervalStateCut {std::size_t node{};bool raise_lower{};double value{};};
struct IntervalImplicitLedger {
 double seed_lower{},seed_upper{};
 std::vector<double> lower,upper;
 std::vector<IntervalStateCut> proof;
 std::size_t sweeps{},seed_attempts{};
};
enum class IntervalScheduleStatus { Certified,StepBudget,WorkBudget,WitnessRejected,Unrepresentable };
struct IntervalScheduleOptions {
 std::size_t maximum_steps{1024},maximum_seed_attempts{8},maximum_sweeps_per_step{20},bisections_per_node{24},
 maximum_row_checks{2000000},maximum_cuts{200000},maximum_verification_work{10000000};
};
struct IntervalScheduleResult {
 IntervalScheduleStatus status{IntervalScheduleStatus::WitnessRejected};
 std::vector<double> lower,upper;
 std::vector<IntervalImplicitLedger> steps;
 std::size_t completed_steps{},row_checks{},verification_work{},cuts{};
 bool tightening_limited{};
};
// Robust simultaneously varying discrete mass-rate/sink/edge/source equation.
// Prior bounds and every parameter in each closed interval are independent;
// exact original row signs enclose every real represented implicit step.
[[nodiscard]] IntervalScheduleStatus verify_interval_implicit_step(
 const IntervalImplicitGraphStep&,std::span<const double> old_lower,std::span<const double> old_upper,
 std::span<const double> lower,std::span<const double> upper,std::size_t maximum_work=10000000);
// Constant-vector certificates from strictly positive lower mass rates,
// followed by exact inward coordinate tightening. Changing mass_rate is not
// modeled as a thermodynamic capacity jump. No continuous-time error bound.
[[nodiscard]] IntervalScheduleResult propagate_interval_implicit_schedule(
 std::span<const IntervalImplicitGraphStep>,std::span<const double> initial_lower,
 std::span<const double> initial_upper,const IntervalScheduleOptions& options={});
}
