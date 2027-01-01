#pragma once

#include "toxal/fem/mesh3d.hpp"

#include <array>
#include <iosfwd>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace toxal::io {

// Gmsh MSH 2.2 ASCII: four-node tetrahedra (type 4), exterior triangles
// (type 2), and optional lower-dimensional line/point records.
// Physical IDs are the first element tag, or zero if no tag is present.
// Exterior faces are always returned in TOXAL's outward orientation;
// untagged exterior faces are included with physical ID zero.
struct GmshTetrahedralMesh3D {
    fem::TetrahedralMesh3D mesh;
    std::vector<fem::BoundaryFace3D> exterior_faces;
    std::vector<int> exterior_physical_tags;
    std::vector<int> volume_physical_tags;
    // Gmsh $PhysicalNames, keyed by (entity dimension, physical tag).
    // Different dimensions may intentionally use the same tag or name.
    std::map<std::pair<int, int>, std::string> physical_names;
};

// A physical triangle explicitly present in the input with exactly two
// incident tetrahedra. Vertices are sorted (no normal convention); cells are
// zero-based mesh element indices in ascending order. This is metadata only:
// it does not prescribe an internal boundary condition or contact resistance.
struct GmshInteriorInterface3D {
    fem::BoundaryFace3D vertices;
    std::array<std::size_t, 2> cells;
    int physical_tag{};
};

// Rejects binary/4.x/high-order or malformed MSH files, missing nodes,
// invalid tetrahedral topology, and triangles that are not exterior faces.
// Node IDs need not be consecutive; output uses consecutive zero-based indices.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh22_tetrahedra(
    std::istream& input
);

// Explicit opt-in: preserve conforming interior physical triangles separately
// from outward exterior faces. The vector is replaced only on success. Orphan
// triangles, duplicates and invalid tetrahedral topology are still rejected.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh22_tetrahedra(
    std::istream& input, std::vector<GmshInteriorInterface3D>& interfaces
);

} // namespace toxal::io
