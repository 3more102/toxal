#pragma once

#include "toxal/fem/mesh3d.hpp"

#include <filesystem>
#include <iosfwd>
#include <vector>

namespace toxal::io {

// Only the physical restart time and absolute nodal temperatures are stored.
// Material data, boundary conditions, integration scheme and solver settings
// belong to the caller's unchanged TransientHeat3DProblem/Options.
struct TransientHeatCheckpoint3D {
    double time{};
    std::vector<double> temperature;
};

// Versioned, human-readable, lossless-double checkpoint. Stores the mesh's
// exact node coordinates and oriented connectivity so a restart cannot silently
// use a different mesh or DOF ordering. Validates all data before writing.
// Streams the canonical format without changing the caller's formatting.
// A sink failure can leave a partial stream; use the file helper when replacing
// an existing checkpoint must be conditional on successful verification.
void write_transient_heat_checkpoint_3d(
    std::ostream& output,
    const fem::TetrahedralMesh3D& mesh,
    double time,
    const std::vector<double>& temperature
);

// Optional v2 writer with a portable CRC-64 over the numerical payload.
// This detects accidental corruption; it is not an authenticity mechanism.
void write_checksummed_transient_heat_checkpoint_3d(
    std::ostream& output,
    const fem::TetrahedralMesh3D& mesh,
    double time,
    const std::vector<double>& temperature
);

// Accepts v1 and v2; v2 is verified before returning the field.
// Rejects wrong versions, altered meshes, malformed/truncated data,
// non-finite values, overlong tokens (more than 128 bytes) and trailing data. Does not alter the supplied mesh.
[[nodiscard]] TransientHeatCheckpoint3D read_transient_heat_checkpoint_3d(
    std::istream& input,
    const fem::TetrahedralMesh3D& expected_mesh
);

// Require v2 and a matching checksum; do not silently accept unprotected v1.
[[nodiscard]] TransientHeatCheckpoint3D read_verified_transient_heat_checkpoint_3d(
    std::istream& input,
    const fem::TetrahedralMesh3D& expected_mesh
);

// Stage a v2 file beside the destination, close it, and verify its CRC, mesh,
// time and every temperature against the supplied data before publication.
// No full second field is allocated for read-back. Failure before replacement
// leaves the previous file intact. This is not a power-loss durability promise.
void save_checksummed_transient_heat_checkpoint_file_3d(
    const std::filesystem::path& destination, const fem::TetrahedralMesh3D& mesh,
    double time, const std::vector<double>& temperature
);

[[nodiscard]] TransientHeatCheckpoint3D load_verified_transient_heat_checkpoint_file_3d(
    const std::filesystem::path& source, const fem::TetrahedralMesh3D& expected_mesh
);

} // namespace toxal::io
