#pragma once

#include "toxal/fem/conductivity_3d.hpp"
#include "toxal/fem/rt1_flux_3d.hpp"

#include <span>
#include <vector>

namespace toxal::fem {

struct RT1ConstitutiveGap3D {
    // sqrt(integral (q + K grad(u))^T K^-1 (q + K grad(u)) dV)
    double global_gap{};
    double maximum_cell_gap{};
    // Original mesh cell numbering. Each is a norm, not its square.
    std::vector<double> cell_gaps;
};

// Exact polynomial integration formula for supplied RT1 cell fields and
// nodal P1 temperatures, with one cellwise constant SPD conductivity tensor
// per tetrahedron. The supplied cell vertex order must exactly match mesh
// connectivity. Does not infer flux admissibility, boundary conditions or
// continuum error. Throws if the inputs or result are not representable.
[[nodiscard]] RT1ConstitutiveGap3D compute_rt1_constitutive_gap_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_temperature,
    std::span<const SymmetricTensor3D> conductivity,
    std::span<const RT1FluxCell3D> flux_cells);

} // namespace toxal::fem
