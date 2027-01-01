#pragma once

#include "toxal/fem/conductivity_3d.hpp"
#include "toxal/fem/mesh3d.hpp"

#include <array>
#include <span>
#include <vector>

namespace toxal::fem {

// Per-cell affine tensor and source values in local tetrahedron vertex order.
// SPD vertex tensors imply SPD throughout the cell by convexity.
struct AffineTensorResidualCell3D {
    std::array<SymmetricTensor3D,4> conductivity;
    std::array<double,4> source;
};

struct AffineNeumannResidualFace3D {
    BoundaryFace3D nodes;
    std::array<double,3> outward_flux; // follows nodes order
};

struct AffineRobinResidualFace3D {
    BoundaryFace3D nodes;
    double transfer_coefficient{}; // constant, nonnegative
    std::array<double,3> ambient; // follows nodes order
};

enum class AffineResidualFaceKind3D { Interior, Neumann, Robin };
struct AffineResidualFace3D {
    BoundaryFace3D nodes; // sorted
    std::size_t first_cell{}, second_cell{}; // second_cell meaningful only for Interior
    AffineResidualFaceKind3D kind{};
    double mismatch_l2{}; // raw surface L2 norm
    double indicator{}; // sqrt(h_F) * mismatch_l2
};

struct AffineResidualCell3D {
    double flux_divergence{}; // signed, constant within cell
    double strong_residual_l2{}; // ||f-div(q)||_L2, q=-K grad(u)
    double volume_indicator{}; // h_K*strong_residual_l2
    double interior_indicator{}; // squared face terms split equally
    double natural_indicator{}; // selected boundary terms
    double indicator{}; // Euclidean combination
};

struct AffineTensorResidualReport3D {
    std::vector<AffineResidualCell3D> cells;
    std::vector<AffineResidualFace3D> faces;
    double global_indicator{};
};

// Exact polynomial residual integration for represented continuous P1 u,
// cellwise affine SPD K and source. For affine q, div(q) is constant and
// normal jumps/mismatches are affine on faces. Only explicitly supplied
// exterior natural faces are checked; others are not assumed insulated.
// This is an unweighted residual indicator, NOT a continuum error bound,
// solution validation or an energy-scaled estimator.
[[nodiscard]] AffineTensorResidualReport3D estimate_affine_tensor_residual_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_values,
    std::span<const AffineTensorResidualCell3D> cells,
    std::span<const AffineNeumannResidualFace3D> neumann = {},
    std::span<const AffineRobinResidualFace3D> robin = {});

} // namespace toxal::fem
