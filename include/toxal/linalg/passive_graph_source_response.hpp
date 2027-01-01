#pragma once
#include "toxal/linalg/passive_graph_nonlinear.hpp"
namespace toxal::linalg {
enum class GraphSourceResponseStatus {
    CertifiedComparison, CertifiedDirectOnly, EndpointsUnavailable, ArithmeticRange, ArithmeticUnsupported
};
struct GraphSourceResponseOptions {
    NonlinearGraphOptions endpoint_options,comparison_options;
    std::size_t maximum_comparison_solves{4};
};
struct GraphSourceResponseResult {
    GraphSourceResponseStatus status{GraphSourceResponseStatus::EndpointsUnavailable};
    std::vector<double> lower,upper,direct_lower,direct_upper;
    // Outward enclosure of effective secant sink coefficients for each node.
    // Valid if CertifiedComparison; not a single point derivative.
    std::vector<double> secant_sink_lower,secant_sink_upper;
    std::size_t endpoint_solves{},comparison_solves{},inactive{},active{},crossing{},ambiguous{};
};
// Enclose the finite difference x(q1)-x(q0) between unique real equilibria
// of the exact-as-supplied passive threshold-sink graph. Existing exact-sign
// root enclosures establish endpoint validity. Monotone positive inverse
// comparison for secant sink bounds, with signed source delta split into
// positive/negative parts, is intersected with outward direct subtraction.
// DirectOnly retains a valid direct enclosure if optional comparison cannot
// be completed. Other statuses have no usable field. Not a local derivative,
// parameter/model uncertainty certificate, continuum or physical result.
// IEEE binary64 round-to-nearest, gradual underflow and no fast-math required
// for the outward arithmetic.
[[nodiscard]] GraphSourceResponseResult enclose_nonlinear_graph_source_response(
    std::span<const ThresholdSink> sinks,std::span<const PassiveGraphLink> links,
    std::span<const double> source_before,std::span<const double> source_after,
    const GraphSourceResponseOptions& options={});
}
