#pragma once
#include <cstddef>
#include <span>
#include <vector>
namespace toxal::linalg {
struct PassiveGraphLink {std::size_t a{},b{};double conductance{};};
struct PassiveGraphOptions {double truncation_relative_tolerance{1e-10};std::size_t maximum_slices{4096},maximum_terms_per_slice{256},maximum_operator_work{100000000};};
enum class PassiveGraphStatus {Converged,SliceBudget,TermBudget,WorkBudget,Unrepresentable};
struct PassiveGraphTransientResult {
 PassiveGraphStatus status{PassiveGraphStatus::Unrepresentable};
 std::vector<double> field; std::size_t slices{},terms{};
 double truncation_bound{},weighted_energy_initial{},weighted_energy_final{};
};
// Source-free finite RC graph, C_i>0, pair conductance g>0,
// nonnegative sink conductance to zero reference, time>=0.
// Analytical omitted Poisson mass estimate only; excludes floating arithmetic
// and model/discretization error. No field on unavailable result.
[[nodiscard]] PassiveGraphTransientResult propagate_passive_graph(
 std::span<const double> capacities,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,std::span<const double> initial,
 double time,const PassiveGraphOptions& options={});
}
