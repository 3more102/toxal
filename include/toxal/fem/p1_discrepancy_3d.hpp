#pragma once

#include "toxal/fem/conductivity_3d.hpp"
#include "toxal/fem/mesh3d.hpp"

#include <span>
#include <vector>

namespace toxal::fem {

struct P1DiscrepancyNorms3D {
    double l2{};
    double weighted_l2{};
    double gradient_l2{};
    double conductivity_energy{};
};

struct P1DiscrepancyReport3D {
    P1DiscrepancyNorms3D total;
    // Contributions on the original element numbering. The global norm is
    // the Euclidean combination of local norms, before final double rounding.
    std::vector<P1DiscrepancyNorms3D> elements;
};

// Exact integration formula for two represented nodal P1 fields on the
// SAME mesh, with positive cellwise constant mass weights and numerically
// positive-definite constant conductivity tensors. An empty weight/tensor
// span denotes 1/identity. No continuum error or between-mesh estimate.
// Computes centered nodal increments before differencing gradients to avoid
// subtracting two large assembled gradients. Accumulates via scaled sums of squares.
// Throws on malformed inputs and non-finite/out-of-double-range results.
[[nodiscard]] P1DiscrepancyReport3D compute_p1_discrepancy_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> lhs,
    std::span<const double> rhs,
    std::span<const double> cell_mass_weights = {},
    std::span<const SymmetricTensor3D> cell_conductivities = {});

} // namespace toxal::fem
