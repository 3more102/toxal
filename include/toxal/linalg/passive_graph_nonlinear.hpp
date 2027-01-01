#pragma once
#include "toxal/linalg/passive_graph_kron.hpp"
namespace toxal::linalg {
struct ThresholdSink {double baseline{},activated{},threshold{};};
enum class NonlinearGraphStatus { Certified,WideCertified,Ungrounded,FactorUnavailable,WorkBudget,IterationLimit,WitnessRejected,Unrepresentable };
struct NonlinearGraphOptions {
 KronOptions factor;
 std::size_t maximum_iterations{128},maximum_certificate_attempts{12},maximum_total_factor_work{100000000},maximum_verification_work{10000000};
 double relative_width_tolerance{1e-10};
};
struct NonlinearGraphResult {
 NonlinearGraphStatus status{NonlinearGraphStatus::WitnessRejected};
 std::vector<double> lower,upper,field;
 std::size_t iterations{},certificate_attempts{},factor_work{},verification_work{},activated_nodes{};
 double observed_maximum_residual{},relative_width{};
};
// F_i(x)= sum_j g_ij(x_i-x_j)+s_i*x_i+h_i*max(x_i-t_i,0)-q_i.
// Graph must be grounded by positive baseline sinks. Exact signs at finite
// binary64 lower/upper vectors imply enclosure of the unique real root.
// This is finite model certification, not continuum/physical verification.
[[nodiscard]] NonlinearGraphResult verify_nonlinear_passive_graph(
 std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
 std::span<const double> source,std::span<const double> lower,std::span<const double> upper,
 std::size_t maximum_work=10000000);
// Active-set solves and exact sign-checked final enclosure. WideCertified
// encloses the root but does not satisfy the requested relative width.
[[nodiscard]] NonlinearGraphResult solve_nonlinear_passive_graph(
 std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
 std::span<const double> source,const NonlinearGraphOptions& options={});
}
