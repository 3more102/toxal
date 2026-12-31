#pragma once
#include "toxal/physics/waveguide_modes_2d.hpp"
#include <span>
namespace toxal::physics {
struct WaveguideResidualIndicator2D {
    // Dimensionless k0-scaled element residual + interface flux jump terms.
    std::vector<double> element_squared;
    double volume_squared{},interior_jump_squared{},natural_boundary_squared{};
    double weighted_field_squared{},relative_indicator{};
};
// A refinement indicator, not a rigorous eigenvalue or continuum error bound.
[[nodiscard]] WaveguideResidualIndicator2D estimate_waveguide_residual_2d(
    const WaveguideModeProblem2D&,const WaveguideMode2D&);
struct WaveguideRefinement2D {
    WaveguideModeProblem2D problem;
    std::size_t coarse_node_count{};
    std::vector<fem::BoundaryEdge2D> midpoint_parent_edges;
    std::vector<std::size_t> parent_elements;
};
// Marked cells split all three edges. Adjacent cells are conformingly split
// only on their shared marked edges (1/2/3 split patterns). Materials inherit
// from parent cells; exterior Dirichlet edge midpoints are preserved.
[[nodiscard]] WaveguideRefinement2D refine_waveguide_cells_2d(
    const WaveguideModeProblem2D&,std::span<const std::size_t> marked_cells);
[[nodiscard]] std::vector<double> prolong_waveguide_field_2d(
    const WaveguideRefinement2D&,std::span<const double> coarse_field);
// Exact squared P1 geometric L2 overlap on the SAME declared mesh.
[[nodiscard]] double waveguide_field_squared_overlap_2d(
    const fem::TriangleMesh2D&,std::span<const double>,std::span<const double>);
struct AdaptiveWaveguideOptions2D {
    std::size_t maximum_refinements{4},maximum_cells{20000};
    double marking_fraction{0.5};
    double target_relative_indicator{0.05};
    double minimum_squared_overlap{0.8};
    double minimum_mode_gap{1e-7};
    linalg::SparseSymmetricEigenOptions eigen{};
};
enum class AdaptiveWaveguideStatus2D { IndicatorReached, RefinementLimit,
    CellLimit, UnresolvedMode, OverlapRejected };
struct AdaptiveWaveguideStep2D {
    std::size_t nodes{},cells{},marked_cells{},subspace{},mass_iterations{};
    double effective_index{},relative_indicator{},relative_eigen_residual{};
    double squared_overlap_from_previous{1.};
};
struct AdaptiveWaveguideResult2D {
    AdaptiveWaveguideStatus2D status{AdaptiveWaveguideStatus2D::UnresolvedMode};
    // Last resolved, overlap-accepted snapshot, or empty if none resolved.
    WaveguideModeProblem2D problem;
    WaveguideMode2D fundamental;
    std::vector<AdaptiveWaveguideStep2D> history;
    std::size_t eigensolves{};
};
// Local residual-marked refinement of the isolated largest scalar guided
// eigenmode. Each accepted mesh must solve and match the prior field through
// prolongation. IndicatorReached means only a heuristic indicator target.
[[nodiscard]] AdaptiveWaveguideResult2D solve_adaptive_waveguide_2d(
    const WaveguideModeProblem2D&,const AdaptiveWaveguideOptions2D& = {});
}
