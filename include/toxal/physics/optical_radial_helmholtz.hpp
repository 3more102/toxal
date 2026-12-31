#pragma once
#include <complex>
#include <cstddef>
#include <span>
#include <vector>
namespace toxal::optics {
// Separable two-dimensional scalar homogeneous annulus, not vector Maxwell.
// Dimensionless radius x=k*r, exp(-i omega t), single nonnegative angular m.
enum class RadialRadiationBoundary {
    ExactOutgoingHankel,
    Sommerfeld,
    CurvatureCorrected,
    AngularAsymptotic // expansion through O(x^-2), used only for x>=max(4,2*m)
};
struct RadialHelmholtzResult {
    std::vector<std::complex<double>> scalar_field;
    std::complex<double> outer_log_derivative; // du/dx = gamma u
    std::complex<double> analytic_boundary_reflection; // incoming/outgoing modal amplitude coefficient
    double outer_flux{},inner_flux{},relative_flux_balance{};
    double relative_free_residual{};
    std::size_t pivot_row_swaps{};
};
// Strictly homogeneous real medium. Unit normalized inner Dirichlet field.
// P1 conforming radial FEM with 4-point Gaussian integration of m²/x term;
// analytic radiation condition at finite outer radius. Only x in [.25,10000]
// and integer m<=32 are supported. No full 2D/3D Maxwell or aperture model.
[[nodiscard]] RadialHelmholtzResult solve_radial_helmholtz(
    std::span<const double> dimensionless_radius,unsigned angular_mode,
    RadialRadiationBoundary boundary=RadialRadiationBoundary::ExactOutgoingHankel);
} // namespace toxal::optics
