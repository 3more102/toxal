#pragma once
#include <cstddef>
#include <span>
namespace toxal::linalg {
struct Binary64AffineLine { double left{},right{}; };
enum class CertifiedEnvelopeStatus { Enclosed, BudgetLimited, ArithmeticRange, ArithmeticUnsupported };
struct CertifiedEnvelopeOptions {
    double absolute_tolerance{1e-12}, relative_tolerance{1e-10};
    std::size_t maximum_lines{4096},maximum_leaves{4096},maximum_depth{40};
};
struct CertifiedEnvelopeIntegral {
    CertifiedEnvelopeStatus status{CertifiedEnvelopeStatus::ArithmeticRange};
    // Sound for exact real affine model of supplied binary64 endpoints on
    // [0,1] only, if Enclosed or BudgetLimited. BudgetLimited is still a
    // valid enclosure, not a tolerance success.
    double lower{},upper{};
    std::size_t leaves{},splits{},linear_leaves{},deepest_level{};
};
// IEEE binary64 nearest rounding, gradual underflow, no fast-math,
// correctly rounded basic operations and std::nextafter required. Uses
// outward intervals enclosing dyadic midpoint evaluations. Chord upper,
// Jensen midpoint lower, or exact affine integral if one signed line
// is proven dominant at both ends. Adaptive subdivision with budgets.
// Does not certify upstream rounded residual/model data or continuum PDEs.
[[nodiscard]] CertifiedEnvelopeIntegral enclose_affine_absolute_envelope(
    std::span<const Binary64AffineLine> lines,const CertifiedEnvelopeOptions& options={});
}
