#pragma once

#include "toxal/fem/interior_flux_jumps_3d.hpp"

#include <functional>
#include <span>
#include <vector>

namespace toxal::fem {

// A selected natural-boundary face with prescribed outward conductive flux.
// Include zero-flux exterior faces explicitly when their residual is wanted.
// Dirichlet faces must not be included.
struct NeumannResidualFace3D {
    BoundaryFace3D face{};
    std::function<double(double, double, double)> outward_flux;
};

// Robin natural face: q.n = h(x) * (u_h(x) - ambient(x)).
struct RobinResidualFace3D {
    BoundaryFace3D face{};
    std::function<double(double, double, double)> transfer_coefficient;
    std::function<double(double, double, double)> ambient_value;
};

enum class BoundaryResidualKind3D { Neumann, Robin };

struct BoundaryFluxResidualFace3D {
    BoundaryFace3D nodes{}; // sorted exterior vertex IDs
    std::size_t owner_cell{};
    double area{};
    double diameter{};
    double mismatch_l2{}; // L2 mismatch to the selected natural BC
    BoundaryResidualKind3D kind{BoundaryResidualKind3D::Neumann};
};

enum class DiffusionResidualScaling3D { Unweighted, CellwiseScalarEnergy };

struct DiffusionResidualIndicators3D {
    // Cell-source residual contribution h_K * ||f||_{L2(K)}.
    std::vector<double> cell_residual_errors;
    // Existing interior normal-flux jump report, shared equally by adjacent cells.
    InteriorFluxJumpReport3D flux_jumps;
    // Nonnegative natural-boundary mismatch contribution per tetrahedron.
    std::vector<double> boundary_residual_errors;
    // Only supplied exterior natural faces are included in this report.
    std::vector<BoundaryFluxResidualFace3D> boundary_residual_faces;
    // Combined nonnegative element indicators: sqrt(cell^2 + face_jump^2 + boundary^2).
    std::vector<double> element_errors;
    // Euclidean aggregate: sqrt(sum_K eta_K^2).
    double total_error{};
    // In energy mode, cell and boundary errors, element errors and total
    // error use inverse-conductivity weights. Flux/jump face diagnostics
    // retain their physical, unweighted values. This vector stores the
    // weighted interior contribution only in energy mode.
    DiffusionResidualScaling3D scaling{DiffusionResidualScaling3D::Unweighted};
    std::vector<double> energy_weighted_interior_errors;
};

// Material-aware P1 residual indicator. The caller supplies one reconstructed
// physical cell flux q=-K grad(u_h) per tetrahedron. This supports scalar or
// symmetric tensor conductivity, including spatially varying material fields.
// Selected Neumann and Robin residuals are integrated on exterior faces.
// Omitted faces are not automatically classified as insulated.
[[nodiscard]] DiffusionResidualIndicators3D estimate_diffusion_residual_error_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_values,
    std::span<const P1TetrahedralFlux3D> cell_fields,
    const std::function<double(double, double, double)>& source,
    std::span<const NeumannResidualFace3D> natural_boundary_faces,
    std::span<const RobinResidualFace3D> robin_boundary_faces,
    std::span<const double> cell_source
);

// Convenience overloads for positive elementwise-constant scalar conductivity.
// The four-argument form includes cell-source and interior-flux-jump terms only.
[[nodiscard]] DiffusionResidualIndicators3D estimate_diffusion_residual_error_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_values,
    std::span<const double> element_conductivity,
    const std::function<double(double, double, double)>& source
);

// Adds selected Neumann mismatch terms on exterior faces. Face winding is
// irrelevant; duplicate, interior or invalid faces are rejected. A positive
// six-point degree-four triangle quadrature integrates the prescribed mismatch.
// Include insulated faces with a zero callback when their residual is wanted.
[[nodiscard]] DiffusionResidualIndicators3D estimate_diffusion_residual_error_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_values,
    std::span<const double> element_conductivity,
    const std::function<double(double, double, double)>& source,
    std::span<const NeumannResidualFace3D> natural_boundary_faces
);

// Includes disjoint explicit Neumann and Robin exterior faces; Robin flux is
// evaluated from the P1 trace at each face quadrature point. Omitted exterior
// faces are not automatically classified as insulated.
[[nodiscard]] DiffusionResidualIndicators3D estimate_diffusion_residual_error_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_values,
    std::span<const double> element_conductivity,
    const std::function<double(double, double, double)>& source,
    std::span<const NeumannResidualFace3D> neumann_boundary_faces,
    std::span<const RobinResidualFace3D> robin_boundary_faces
);

// Energy-scaled residual indicator for positive isotropic conductivity
// constant on each cell. Includes additive cell sources; natural boundary
// faces must be selected explicitly. Heuristic, not a certified bound.
// h_K^2/k_K for cell terms; h_F/max(k_K,k_L) for interior flux jumps;
// h_F/k_K for natural boundary mismatch. Physical flux diagnostics are raw.
[[nodiscard]] DiffusionResidualIndicators3D estimate_cellwise_diffusion_energy_residual_3d(
    const ScalarDiffusion3DProblem& problem,
    std::span<const double> nodal_values,
    std::span<const NeumannResidualFace3D> natural_boundary_faces = {},
    std::span<const RobinResidualFace3D> robin_boundary_faces = {});

} // namespace toxal::fem
