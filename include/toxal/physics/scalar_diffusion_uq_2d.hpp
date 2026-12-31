#pragma once
#include "toxal/fem/diffusion_2d.hpp"
#include <cstdint>
namespace toxal::physics {
// Independent uniform multipliers, sampled using an explicitly seeded
// Latin hypercube. Degenerate intervals are deterministic controls.
struct DiffusionUQRange2D { double lower{1},upper{1}; };
struct DiffusionUQOptions2D {
    DiffusionUQRange2D conductivity, source;
    std::uint64_t seed{42};
    std::size_t samples{32}, coarse_subdivisions{8}, refinement_factor{2};
    double exceedance_threshold{0};
};
struct DiffusionUQRectangle2D {
    double width{1},height{1};
    // Positive reference coefficient, finite source, and fixed trace.
    // The coefficient and source receive independent multipliers.
    std::function<double(double,double)> reference_conductivity;
    std::function<double(double,double)> reference_source;
    std::function<double(double,double)> dirichlet_value;
};
struct DiffusionUQSummary2D {
    double mean{},sample_standard_deviation{},minimum{},maximum{},p05{},p50{},p95{};
    double fraction_strictly_above_threshold{};
};
struct DiffusionUQSample2D {
    std::size_t conductivity_stratum{},source_stratum{};
    double conductivity_multiplier{},source_multiplier{};
    double coarse_area_mean{},fine_area_mean{},coarse_maximum{},fine_maximum{};
    double coarse_true_residual{},fine_true_residual{};
};
struct DiffusionUQResult2D {
    std::vector<DiffusionUQSample2D> samples;
    DiffusionUQSummary2D coarse_area_mean,fine_area_mean,coarse_maximum,fine_maximum;
    // Signed paired fine-coarse changes, NOT stochastic SD and NOT bounds.
    DiffusionUQSummary2D paired_mean_change,paired_maximum_change;
    double area_mean_change_rms{},maximum_change_rms{};
    std::size_t coarse_nodes{},fine_nodes{};
};
// Fully prescribed Dirichlet rectangle, native P1 finite elements.
// Area mean integrates the discrete field exactly. Max is over vertices.
// All samples must converge; no silent drops or replacement of failures.
// No distribution inference, continuum error certificate, or validation.
[[nodiscard]] DiffusionUQResult2D solve_scalar_diffusion_uq_2d(
    const DiffusionUQRectangle2D&,const DiffusionUQOptions2D&,
    const linalg::SolverOptions& = {});
}
