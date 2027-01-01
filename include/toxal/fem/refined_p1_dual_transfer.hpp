#pragma once

#include "toxal/fem/mesh_refinement_2d.hpp"
#include "toxal/fem/mesh_refinement_3d.hpp"

namespace toxal::fem {

// Restriction of a fine-grid nodal LOAD (e.g. W), not nodal temperature:
// P^T f, where P injects original vertices and interpolates edge midpoints
// with weights 1/2,1/2. This is the algebraic transpose of the real P1
// refinement map, not its inverse or the transpose of floating rounding.
// It preserves total load and virtual work in exact arithmetic; binary64
// outputs are rounded once per coarse node, not necessarily exactly
// conservative after independently rounding their sum.
using RefinedP1Edge = std::array<std::size_t,2>;

[[nodiscard]] std::vector<double> restrict_refined_p1_dual_load(
    std::size_t coarse_node_count,
    std::span<const RefinedP1Edge> midpoint_parent_edges,
    std::span<const double> fine_nodal_load);

// Convenience overloads for actual uniform 2D and uniform/adaptive 3D
// refinement results. Validates map sizes, finite data, unique non-loop
// edges and endpoint bounds. Requires round-to-nearest; rejects a truly
// unrepresentable rounded output. Does not solve a PDE.
[[nodiscard]] std::vector<double> restrict_refined_p1_dual_load(
    const RefinedTriangleMesh2D& refined,std::span<const double> fine_nodal_load);
[[nodiscard]] std::vector<double> restrict_refined_p1_dual_load(
    const RefinedTetrahedralMesh3D& refined,std::span<const double> fine_nodal_load);
} // namespace toxal::fem
