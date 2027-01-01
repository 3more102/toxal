#pragma once
#include "toxal/linalg/passive_graph_uniformization.hpp"
#include <utility>
namespace toxal::linalg {
enum class KronStatus { Reduced, Ungrounded, WorkBudget, FillBudget, Unrepresentable };
struct KronOptions { std::size_t maximum_work{10000000}, maximum_edges{1000000}; };
struct KronElimination {
 std::size_t node{};
 long double offset{};
 std::vector<std::pair<std::size_t,long double>> weights;
 long double pivot{}; // reusable elimination factor
};
struct KronResult {
 KronStatus status{KronStatus::Unrepresentable};
 std::vector<std::size_t> retained;
 std::vector<double> sink,source;
 std::vector<PassiveGraphLink> links; // indices in retained order
 std::vector<KronElimination> reverse_recipe;
 std::size_t original_nodes{},work{},peak_edges{};
};
// Steady grounded passive graph only: L x = source. Nonnegative sink,
// strictly positive edges, signed sources. Retained indices may be empty.
// Exact-arithmetic Schur complement via positive star-mesh transformations;
// numerical values are rounded, not certified intervals. No dynamic equivalence.
[[nodiscard]] KronResult reduce_passive_graph(
 std::span<const double> sink,std::span<const PassiveGraphLink> links,
 std::span<const double> source,std::span<const std::size_t> retained,
 const KronOptions& options={});
// Reconstruct in original node order, given a reduced solution in retained order.
// Throws on invalid result/field or unrepresentable reconstruction.
[[nodiscard]] std::vector<double> reconstruct_passive_graph(
 const KronResult& reduced,std::span<const double> retained_field);
}
