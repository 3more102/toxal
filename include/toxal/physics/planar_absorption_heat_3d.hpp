#pragma once
#include "toxal/fem/mesh3d.hpp"

#include <span>
#include <memory>
#include <vector>

namespace toxal::physics {

struct PlanarAbsorptionHeat3D {
    // Use in ScalarDiffusion3DProblem::cell_source, in original mesh order.
    std::vector<double> cell_density_W_m3;
    std::vector<double> slab_power_W;
    double incident_W{};
    double absorbed_W{};
    // Nonempty only for the P1 projection. Use as assembled nodal loads,
    // not in addition to the diagnostic cell_density_W_m3.
    std::vector<double> nodal_load_W;
};

// Map normal-incidence planar optical cell absorptances to a 3D thermal mesh.
// z_planes_m sets the shared physical z coordinates, and area_m2 is the
// constant illuminated cross-sectional area. The caller supplies a conforming
// mesh partition of this aperture; all tetrahedra must lie in one slab without
// crossing a plane, and each slab volume is checked. No geometry reconstruction,
// optical feedback, or nonuniform illumination is implied.
[[nodiscard]] PlanarAbsorptionHeat3D
project_planar_absorption_heat_3d(const fem::TetrahedralMesh3D& mesh,
    std::span<const double> z_planes_m, std::span<const double> cell_absorptance,
    double incident_flux_W_m2, double area_m2);

// Conservative cell-average transfer to tetrahedra that may cross optical
// planes. Exact plane/tetrahedron volume fractions preserve total source power;
// crossed cells do not resolve the within-cell heat profile. The same
// constant-area partition assumption applies, including the slab volume check.
[[nodiscard]] PlanarAbsorptionHeat3D
project_nonmatching_planar_absorption_heat_3d(const fem::TetrahedralMesh3D& mesh,
    std::span<const double> z_planes_m, std::span<const double> cell_absorptance,
    double incident_flux_W_m2, double area_m2);

// Integrates all four original P1 shapes on each cut subvolume and assembles
// their optical loads in mesh-node order. Throws on unresolved geometry.
[[nodiscard]] PlanarAbsorptionHeat3D
project_planar_absorption_p1_heat_3d(const fem::TetrahedralMesh3D& mesh,
    std::span<const double> z_planes_m, std::span<const double> cell_absorptance,
    double incident_flux_W_m2, double area_m2);

// Volume-average a finite signed P1 nodal field over each optical slab.
// Exact cut-cell moments are reciprocal to the ConsistentP1 source transfer.
// The same constant-aperture and nonmatching-mesh rules apply.
[[nodiscard]] std::vector<double> average_planar_p1_field_3d(
    const fem::TetrahedralMesh3D& mesh, std::span<const double> z_planes_m,
    std::span<const double> nodal_field, double area_m2);

// Immutable snapshot of exact nonmatching mesh/plane intersections. Build once
// and reuse for multiple optical loads and reciprocal P1 field averages.
// The snapshot owns its geometry; changing the original mesh cannot change it.
// Storage scales with intersecting cell/slab pairs, not cells times slabs.
class PlanarP1Transfer3D {
public:
    PlanarP1Transfer3D(const fem::TetrahedralMesh3D& mesh,
                       std::span<const double> z_planes_m, double area_m2);
    [[nodiscard]] PlanarAbsorptionHeat3D project(
        std::span<const double> cell_absorptance, double incident_flux_W_m2,
        bool assemble_p1) const;
    [[nodiscard]] std::vector<double> average(
        std::span<const double> nodal_field) const;
    [[nodiscard]] std::size_t stored_intersections() const noexcept;
private:
    struct Impl;
    std::shared_ptr<const Impl> geometry_;
};

} // namespace toxal::physics
