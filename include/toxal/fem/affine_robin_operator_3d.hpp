#pragma once

#include "toxal/fem/mesh3d.hpp"

#include <array>
#include <span>
#include <vector>

namespace toxal::fem {

struct AffineRobinFaceData3D {
    BoundaryFace3D nodes;
    std::array<double,3> transfer; // nonnegative P1 values, follows nodes order
    std::array<double,3> ambient;  // P1 values, follows nodes order
};

struct AffineRobinFaceOperator3D {
    double area{};
    // M_ij = integral_F h N_i N_j; b_i = integral_F h T_ambient N_i.
    std::array<std::array<double,3>,3> matrix{};
    std::array<double,3> ambient_load{};
    // integral_F h (T - T_ambient) N_i; exact signed product sums before geometric scaling.
    std::array<double,3> outward_nodal_heat{};
    double net_outward_heat{};
    // sqrt(integral_F h (T-T_ambient)^2), a nonnegative weighted face norm.
    double weighted_temperature_gap{};
};

struct AffineRobinBoundaryOperator3D {
    std::vector<AffineRobinFaceOperator3D> faces; // caller order, local node order
    std::vector<double> outward_nodal_heat; // global mesh node order
    double net_outward_heat{};
    double weighted_temperature_gap{};
};

// Exact polynomial moment formulas for local affine h >= 0, ambient and P1
// temperature on a planar triangular face. This is an opt-in local operator,
// not a change to the solver's callback quadrature or a continuum certificate.
[[nodiscard]] AffineRobinFaceOperator3D integrate_affine_robin_face_3d(
    const std::array<Point3D,3>& vertices,
    const std::array<double,3>& transfer,
    const std::array<double,3>& ambient,
    const std::array<double,3>& temperature);

// Assemble outward boundary heat on unique explicitly selected EXTERIOR
// tetrahedral faces; no unselected face assumptions or volume solve.
// Local matrices remain available in caller ordering.
[[nodiscard]] AffineRobinBoundaryOperator3D assemble_affine_robin_boundary_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_temperature,
    std::span<const AffineRobinFaceData3D> faces);

} // namespace toxal::fem
