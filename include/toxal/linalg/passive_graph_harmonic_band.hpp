#pragma once
#include "toxal/linalg/passive_graph_harmonic.hpp"
namespace toxal::linalg {
enum class GraphHarmonicBandStatus {Certified,WideCertified,Uncertified,WorkBudget};
struct GraphHarmonicBandOptions {
 std::size_t maximum_cells{256},maximum_depth{32};
 double absolute_tolerance{1e-6},relative_tolerance{1e-3};
 GraphHarmonicOptions solver;
};
struct GraphHarmonicBandCell {
 double frequency_lower{},frequency_upper{},center{},singular_value_lower{},weighted_error_upper{};
 std::size_t depth{};
 bool certified{};
 GraphHarmonicResult center_solution;
 std::vector<RelaxationInterval> magnitudes,center_magnitudes;
};
struct GraphHarmonicBandResult {
 GraphHarmonicBandStatus status{GraphHarmonicBandStatus::Uncertified};
 std::vector<GraphHarmonicBandCell> cover;
 // Per component: enclose min and max |x_i| over the entire closed band.
 std::vector<RelaxationInterval> minimum_magnitude,maximum_magnitude;
 std::size_t solves{},solver_work{},relaxation_work{},factor_work{};
};
// Fixed passive finite linear graph with fixed complex source, frequency band
// 0 <= lower <= upper. No continuum or measured response guarantee.
// WideCertified preserves a complete enclosure, not requested cell tolerance.
// Uncertified/WorkBudget must not be interpreted as an entire-band result.
[[nodiscard]] GraphHarmonicBandResult enclose_graph_harmonic_band(
 std::span<const double> capacity,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,std::span<const std::complex<double>> source,
 double frequency_lower,double frequency_upper,const GraphHarmonicBandOptions& options={});
}
