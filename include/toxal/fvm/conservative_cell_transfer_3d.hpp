#pragma once

#include <array>
#include <span>
#include <vector>

namespace toxal::fvm {

// Face coordinates (metres) for x, y and z. Cells are ordered with x
// fastest, then y, then z, as in the 3D Cartesian heat solver.
using CartesianCellFaces3D = std::array<std::vector<double>,3>;

// Transfer an intensive cell-average field (e.g. volumetric heating in W/m³)
// between orthogonal grids with identical bounds on each axis. Treats each
// source cell as piecewise constant and preserves its volume integral over
// the box up to roundoff. Signed fields are permitted. This is first-order
// transfer, not general mesh interpolation or an energy-conserving map for
// temperature with spatially varying volumetric heat capacity.
//
// Axes must have at least two finite, strictly increasing faces. No clipping,
// extrapolation, or domain-matching tolerance. Throws std::invalid_argument
// on invalid geometry, nonfinite values or source field size mismatch.
[[nodiscard]] std::vector<double> transfer_cell_averages_3d(
    const CartesianCellFaces3D& source_faces,
    const CartesianCellFaces3D& destination_faces,
    std::span<const double> source_cell_averages);

} // namespace toxal::fvm
