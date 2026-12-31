#pragma once
#include "toxal/physics/cartesian_optical_heat_3d.hpp"
#include "toxal/fem/mesh3d.hpp"

namespace toxal::physics {
struct CartesianTetraHeat3D {
    // Exact conservative cell average for diagnostics, or P1 assembled
    // nodal load: use one, not both, in a thermal problem.
    std::vector<double> cell_density_W_m3;
    std::vector<double> nodal_load_W;
    std::vector<double> source_cell_covered_volume_m3;
    double source_power_W;
    double deposited_power_W;
    double max_relative_source_volume_defect;
    double max_relative_tetra_volume_defect;
    // First moment in normalized box coordinates, divided by total power.
    double max_normalized_first_moment_defect;
    std::size_t candidate_pairs,positive_intersections;
};
// Map declared nonnegative, piecewise constant Cartesian cell volumetric
// heating (x-fast) onto a conforming tetrahedral partition of the same
// rectangular box. Convex box/tet cuts integrate original P1 functions
// in all three axes. Source and tet coverage, boundary location, load
// positivity, total power and normalized first moments are audited.
// No artificial extrapolation or renormalization. Mesh partition is a
// caller contract, not a general global geometric overlap certificate.
[[nodiscard]] CartesianTetraHeat3D project_cartesian_tetra_heat_3d(
    const fvm::CartesianCellFaces3D&,std::span<const double> source_density_W_m3,
    const fem::TetrahedralMesh3D&);
struct CartesianOpticalTetraHeat3D {
    CartesianOpticalHeat3D cartesian;
    CartesianTetraHeat3D tetrahedral;
};
// Existing audited planar Helmholtz→nonmatching Cartesian cell averages,
// then exact conservative Cartesian→tetra P1 load. Sequential projection
// intentionally retains the source Cartesian cell averaging; not direct
// optical subcell gradients or arbitrary 3D optical beam reconstruction.
[[nodiscard]] CartesianOpticalTetraHeat3D project_cartesian_optical_tetra_heat_3d(
    const fvm::CartesianCellFaces3D&,std::span<const double> optical_planes_m,
    std::span<const optics::Complex> relative_permittivity,
    const PlanarIllumination&,const fem::TetrahedralMesh3D&);
}
