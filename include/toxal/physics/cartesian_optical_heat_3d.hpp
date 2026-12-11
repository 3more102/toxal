#pragma once

#include "toxal/fvm/conservative_cell_transfer_3d.hpp"
#include "toxal/physics/optical_helmholtz_power_audit.hpp"

#include <span>
#include <vector>

namespace toxal::physics {

struct PlanarIllumination {
    double vacuum_wavelength_m{};
    double incident_index{1.};
    double exit_index{1.};
    double irradiance_W_m2{};
};

struct CartesianOpticalHeat3D {
    optics::Helmholtz1DResult optical;
    optics::HelmholtzPowerAudit optical_power_audit;
    // Optical contribution only. Add to, rather than replace, any existing
    // background source when constructing the thermal problem.
    std::vector<double> cell_density_W_m3;
    double incident_W{};
    double absorbed_W{};
};

// One-way, normal-incidence optical heating of a fully illuminated constant
// aperture. The target Cartesian grid and the optical planes must share the
// two end z coordinates exactly; interior faces need not align. Deposits
// audited P1 Helmholtz slab losses uniformly within each optical slab, then
// conservatively transfers the volumetric source to the target cells. No
// thermal feedback, lateral optical variation or temperature solve.
[[nodiscard]] CartesianOpticalHeat3D project_cartesian_optical_heat_3d(
    const fvm::CartesianCellFaces3D& target_faces,
    std::span<const double> optical_planes_m,
    std::span<const optics::Complex> relative_permittivity,
    const PlanarIllumination& illumination);

} // namespace toxal::physics
