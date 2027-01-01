#pragma once
#include "toxal/linalg/passive_graph_nonlinear.hpp"
namespace toxal::linalg {
struct NonlinearImplicitStep {
 std::vector<double> mass_rate,source;
 std::vector<ThresholdSink> sinks;
 std::vector<PassiveGraphLink> links;
};
enum class NonlinearScheduleStatus { Certified,StepBudget,FactorUnavailable,WorkBudget,WitnessRejected,Unrepresentable };
struct NonlinearScheduleOptions {
 NonlinearGraphOptions point_solver;
 std::size_t maximum_steps{1024},maximum_attempts_per_step{12},
 maximum_total_factor_work{100000000},maximum_inner_verification_work{10000000},maximum_outer_verification_work{10000000};
};
struct NonlinearImplicitLedger {
 std::vector<double> lower,upper,representative;
 // Observed quadratic balance with this step's declared mass rates.
 // Not physical heat energy and not a rigorous arithmetic bound.
 double quadratic_before{},quadratic_after{},increment_dissipation{},sink_edge_dissipation{},source_work{},balance_defect{},maximum_width{};
 std::size_t attempts{};
};
struct NonlinearScheduleResult {
 NonlinearScheduleStatus status{NonlinearScheduleStatus::WitnessRejected};
 std::vector<double> lower,upper;
 std::vector<NonlinearImplicitLedger> steps;
 std::size_t completed_steps{},factor_work{},inner_verification_work{},outer_verification_work{};
};
// Exact sign check on the original discrete equation
// m_i (x_i - previous_i) + F_i(x) = 0, m_i>0 given as binary64 C_i/dt.
// For any previous state in [old_lower,old_upper], certified [lower,upper]
// encloses the unique real implicit state. No physical or continuous-time error claim.
[[nodiscard]] NonlinearScheduleStatus verify_nonlinear_implicit_step(
 const NonlinearImplicitStep&,std::span<const double> old_lower,std::span<const double> old_upper,
 std::span<const double> lower,std::span<const double> upper,std::size_t maximum_work=10000000);
// Monotone interval propagation across represented backward-Euler steps.
// Changing mass_rate does not model a thermodynamic capacity jump.
[[nodiscard]] NonlinearScheduleResult propagate_nonlinear_implicit_schedule(
 std::span<const NonlinearImplicitStep> steps,std::span<const double> initial,
 const NonlinearScheduleOptions& options={});
}
