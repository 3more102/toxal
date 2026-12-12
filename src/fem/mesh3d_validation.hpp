#pragma once

#include "toxal/fem/mesh3d.hpp"

#include <cstddef>

namespace toxal::fem::detail {

// Revalidate topology without sorting all cell or face keys at once when the
// least-vertex bins fit the staging target. Rare overfull single bins
// keep the original exact validator semantics by using the full staging.
void validate_checkpoint_mesh_3d(
    const TetrahedralMesh3D& mesh, std::size_t topology_staging_target=4U*1024U*1024U);

// Exposed internally for differential verification of ordered extraction.
[[nodiscard]] std::vector<BoundaryFace3D> extract_bounded_boundary_faces_3d(
    const TetrahedralMesh3D& mesh, std::size_t staging_target
);

} // namespace toxal::fem::detail
