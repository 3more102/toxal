#include "toxal/physics/cartesian_optical_heat_3d.hpp"
#include "planar_optical_power_gate.hpp"

#include <cmath>
#include <stdexcept>

namespace toxal::physics {

CartesianOpticalHeat3D project_cartesian_optical_heat_3d(
    const fvm::CartesianCellFaces3D& target_faces,
    std::span<const double> planes, std::span<const optics::Complex> epsilon,
    const PlanarIllumination& light) {
    if (target_faces[0].size()<2 || target_faces[1].size()<2 ||
        target_faces[2].size()<2 || planes.size()<2 ||
        target_faces[2].front()!=planes.front() || target_faces[2].back()!=planes.back())
        throw std::invalid_argument("Optical and thermal z extents must match.");
    const auto width=target_faces[0].back()-target_faces[0].front();
    const auto height=target_faces[1].back()-target_faces[1].front();
    const auto area=width*height;
    if (!(width>0 && height>0 && area>0) || !std::isfinite(area) ||
        !std::isfinite(light.irradiance_W_m2) || light.irradiance_W_m2<0)
        throw std::invalid_argument("Invalid Cartesian optical aperture or irradiance.");

    CartesianOpticalHeat3D out;
    out.incident_W=light.irradiance_W_m2*area;
    if (!std::isfinite(out.incident_W))
        throw std::overflow_error("Cartesian incident power exceeds range.");
    out.optical=optics::solve_helmholtz_1d(
        light.vacuum_wavelength_m,light.incident_index,light.exit_index,planes,epsilon);
    out.optical_power_audit=optics::audit_helmholtz_cell_power(
        light.vacuum_wavelength_m,light.incident_index,planes,epsilon,out.optical);
    detail::require_planar_optical_power_balance(out.optical,out.optical_power_audit);
    out.absorbed_W=out.incident_W*out.optical.absorptance;
    if (!std::isfinite(out.absorbed_W))
        throw std::overflow_error("Cartesian absorbed power exceeds range.");
    std::vector<double> slab_heat(epsilon.size());
    for (std::size_t i=0;i<epsilon.size();++i) {
        slab_heat[i]=light.irradiance_W_m2*out.optical.cell_absorptance[i]/
                    (planes[i+1]-planes[i]);
        if (!std::isfinite(slab_heat[i]))
            throw std::overflow_error("Cartesian optical source density exceeds range.");
    }
    const fvm::CartesianCellFaces3D slabs{{
        {target_faces[0].front(),target_faces[0].back()},
        {target_faces[1].front(),target_faces[1].back()},
        {planes.begin(),planes.end()}}};
    out.cell_density_W_m3=fvm::transfer_cell_averages_3d(slabs,target_faces,slab_heat);
    return out;
}

} // namespace toxal::physics
