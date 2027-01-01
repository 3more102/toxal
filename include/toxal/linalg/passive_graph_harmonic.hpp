#pragma once
#include "toxal/linalg/passive_graph_relaxation.hpp"
#include <complex>
namespace toxal::linalg {
enum class GraphHarmonicStatus {Certified,Uncertified,WorkBudget,ArithmeticRange};
struct GraphHarmonicOptions {std::size_t maximum_nodes{128},maximum_work{10000000};GraphRelaxationOptions relaxation;};
struct GraphHarmonicResult {
 GraphHarmonicStatus status{GraphHarmonicStatus::Uncertified};
 std::vector<std::complex<double>> field;
 std::vector<double> component_error_upper;
 double residual_weighted_upper{},spectral_rate_lower{},singular_value_lower{},field_weighted_error_upper{};
 std::size_t work{},relaxation_work{},factor_work{};
};
// Finite linear passive harmonic model (L+i omega C)x=f; C diagonal positive.
// Certified bounds refer to represented binary64 model data, not continuum.
// If status is not Certified, field/error outputs must not be accepted.
[[nodiscard]] GraphHarmonicResult solve_graph_harmonic(std::span<const double> capacity,
 std::span<const double> sink,std::span<const PassiveGraphLink> links,
 std::span<const std::complex<double>> source,double omega,const GraphHarmonicOptions& options={});
}
