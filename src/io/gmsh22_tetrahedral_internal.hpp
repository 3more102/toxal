#pragma once

#include "nova/io/gmsh22_tetrahedral.hpp"

#include <string_view>

namespace nova::io::detail {

// The caller consumed the exact $MeshFormat marker and its settings line.
[[nodiscard]] GmshTetrahedralMesh3D read_gmsh22_after_format_line(
    std::istream& input, std::string_view format_line);

} // namespace nova::io::detail
