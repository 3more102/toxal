#pragma once

#include "toxal/io/gmsh22_tetrahedral.hpp"

#include <iosfwd>

namespace toxal::io {

// Import first-order tetrahedral meshes from ASCII Gmsh MSH 2.2 or 4.1.
// MSH 4.1 supports sparse IDs, multiple node/element entity blocks,
// parametric node records, and one physical group per geometric entity.
// Binary files, partitioned/periodic metadata, high-order elements and
// multiple physical tags on one entity are rejected, never silently dropped.
// The resulting mesh and outward exterior faces use TOXAL's validated MSH 2.2
// topology and physical-group semantics.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh_tetrahedra(std::istream& input);

// Opt-in for conforming tagged internal interfaces; never exposed as exterior
// faces. The output metadata vector is replaced only after successful import.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh_tetrahedra(
    std::istream& input, std::vector<GmshInteriorInterface3D>& interfaces);

} // namespace toxal::io
