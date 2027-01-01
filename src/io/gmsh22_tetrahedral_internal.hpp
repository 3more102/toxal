#pragma once

#include "toxal/io/gmsh22_tetrahedral.hpp"

#include <string_view>

namespace toxal::io::detail {

// The caller consumed the exact $MeshFormat marker and its settings line.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh22_after_format_line(
    std::istream& input, std::string_view format_line,
    std::vector<GmshInteriorInterface3D>* interfaces = nullptr);

} // namespace toxal::io::detail
