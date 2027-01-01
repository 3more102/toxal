#pragma once

#include "toxal/fem/diffusion_3d.hpp"

#include <span>
#include <vector>

namespace toxal::fem {

// Per-cell physical gradient and element-averaged diffusive flux q = -K grad(u).
// Entries follow TetrahedralMesh3D::elements ordering. P1 gradients are constant
// per cell; the material is sampled using the same positive degree-two
// tetrahedral quadrature rule as the TOXAL 3D FEM assembly.
struct P1TetrahedralFlux3D {
    Point3D gradient;
    Point3D flux;
};

// Finite binary64 gradient products are accumulated exactly around the
// reference vertex, then rounded once. Flux uses exact products of that
// rounded gradient and material samples, rounded once after their equal-weight
// mean. The exact accumulation requires round-to-nearest mode. Geometry and
// material callback evaluations remain floating-point, not interval arithmetic.
// No solver is run. The caller supplies its P1 nodal field (e.g. a stationary
// diffusion result). Uses the same conductivity selection as the solve.
// Throws on invalid topology, nonfinite nodal data or invalid conductivity.
[[nodiscard]] std::vector<P1TetrahedralFlux3D> evaluate_p1_tetrahedral_flux_3d(
    const ScalarDiffusion3DProblem& problem,
    std::span<const double> nodal_values
);

} // namespace toxal::fem
