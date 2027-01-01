#pragma once
#include "toxal/linalg/passive_graph_harmonic.hpp"
namespace toxal::linalg {
struct HarmonicGoalRectangle {RelaxationInterval real,imag;};
enum class HarmonicGoalStatus {Certified,PrimalUnavailable,AdjointUnavailable,ArithmeticRange};
struct HarmonicGoalResult {
 HarmonicGoalStatus status{HarmonicGoalStatus::PrimalUnavailable};
 GraphHarmonicResult primal,adjoint;
 HarmonicGoalRectangle direct,corrected,intersection;
 // Bounds on complex absolute error of uncorrected/adjoint-corrected center.
 double direct_error_upper{},correction_remainder_upper{};
 HarmonicGoalRectangle primal_center,dual_correction;
};
// Certified complex goal g^H x for finite passive graph (L+i omega C)x=f.
// Adjoint solves (L-i omega C)y=g; residual correction y^H(f-Az).
// Outputs valid only when status Certified. No continuum/device guarantee.
[[nodiscard]] HarmonicGoalResult certify_graph_harmonic_goal(
 std::span<const double> capacity,std::span<const double> sink,
 std::span<const PassiveGraphLink> links,std::span<const std::complex<double>> source,
 double omega,std::span<const std::complex<double>> goal,
 const GraphHarmonicOptions& options={});
}
