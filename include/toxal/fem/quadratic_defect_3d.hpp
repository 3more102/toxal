#pragma once

#include "toxal/fem/error_norms_3d.hpp"

namespace toxal::fem {

// Global edge numbering: each pair is sorted, then all pairs sorted
// lexicographically; every tetrahedral edge occurs once.
using DefectEdge3D = std::array<std::size_t, 2>;
[[nodiscard]] std::vector<DefectEdge3D> quadratic_defect_edges_3d(
    const TetrahedralMesh3D& mesh);

// The continuous piecewise-quadratic discrepancy on each tetrahedron is
// sum_i vertex_defect[i]*lambda_i + 4*sum_(i,j) edge_surplus[ij]*lambda_i*lambda_j.
// Edge surplus is the discrepancy at the midpoint minus its linearly
// interpolated vertex discrepancy. Supply these directly (e.g. P2-P1)
// to avoid subtracting large independently reconstructed fields.
// Values are finite binary64; integration uses exact polynomial moments
// with floating-point arithmetic. No PDE solve or continuum error bound.
// Returns L2, H1 seminorm and H1 over the mesh.
[[nodiscard]] ErrorNorms3D compute_quadratic_defect_norms_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> vertex_defect,
    std::span<const double> edge_surplus);
} // namespace toxal::fem
