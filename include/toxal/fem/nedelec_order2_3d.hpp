#pragma once

#include "toxal/fem/nedelec_tetrahedron_3d.hpp"
#include <compare>

namespace toxal::fem {

// Canonical entity/mode identifier: 2 coefficients on each edge and each
// triangular face. Nodes are sorted ascending. Edge keys repeat the second
// endpoint in nodes[2]. Coefficients are basis amplitudes, not dual moments.
struct NedelecOrder2Dof3D {
    enum class Entity { Edge, Face };
    Entity entity{};
    std::array<std::size_t,3> nodes{};
    unsigned mode{};
    auto operator<=>(const NedelecOrder2Dof3D&) const = default;
};

using EdgeMatrix20 = std::array<std::array<double,20>,20>;
struct NedelecOrder2Tetrahedron3D {
    std::array<NedelecOrder2Dof3D,20> dofs{};
    std::array<EdgeVector3D,4> gradients{};
    // lambda[a]*(lambda[b]*grad(lambda[c])-lambda[c]*grad(lambda[b])).
    // Local barycentric indices are stored in canonical global orientation.
    std::array<std::array<unsigned,3>,20> basis_indices{};
    double volume{};
};

[[nodiscard]] NedelecOrder2Tetrahedron3D make_nedelec_order2_tetrahedron_3d(
    const TetrahedralMesh3D& mesh,std::size_t element);
struct NedelecOrder2Evaluation3D {
    std::array<EdgeVector3D,20> value{},curl{};
};
// (r,s,t) refer to the *original* input connectivity's local coordinates;
// extrapolation outside the reference cell is allowed for finite arguments.
[[nodiscard]] NedelecOrder2Evaluation3D evaluate_nedelec_order2_3d(
    const NedelecOrder2Tetrahedron3D&,double r,double s,double t);
struct NedelecOrder2Matrices3D {
    EdgeMatrix20 curl_curl{},mass{};
};
// Affine tetrahedron, homogeneous material per cell. Exact barycentric
// polynomial moments of degree four (mass) and two (curl-curl).
[[nodiscard]] NedelecOrder2Matrices3D nedelec_order2_element_matrices_3d(
    const NedelecOrder2Tetrahedron3D&);
} // namespace toxal::fem
