#include "toxal/physics/planar_photothermal_3d.hpp"
#include "planar_optical_power_gate.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <optional>

namespace toxal::physics {

namespace {
PlanarPhotothermal3DResult solve_planar_at_permittivity(
    const PlanarPhotothermal3DProblem& problem,
    std::span<const optics::Complex> permittivity,
    const linalg::SolverOptions& thermal_options,
    const PlanarP1Transfer3D* transfer = nullptr) {
    const auto& base = problem.thermal.cell_source;
    const auto n = problem.thermal.mesh.elements.size();
    if ((!base.empty() && base.size() != n)
        || !std::all_of(base.begin(), base.end(), [](double x) { return std::isfinite(x); })) {
        throw std::invalid_argument("Invalid background source in planar photothermal coupling.");
    }
    if (!std::isfinite(problem.irradiance_W_m2) || problem.irradiance_W_m2 < 0.0
        || !std::isfinite(problem.aperture_m2) || problem.aperture_m2 <= 0.0) {
        throw std::invalid_argument("Invalid planar photothermal irradiance or aperture.");
    }
    PlanarPhotothermal3DResult result;
    result.optical = optics::solve_helmholtz_1d(
        problem.vacuum_wavelength_m, problem.incident_index, problem.exit_index,
        problem.optical_planes_m, permittivity);
    result.optical_power_audit = optics::audit_helmholtz_cell_power(
        problem.vacuum_wavelength_m, problem.incident_index, problem.optical_planes_m,
        permittivity, result.optical);
    detail::require_planar_optical_power_balance(result.optical,result.optical_power_audit);
    const auto require_converged = [&] {
        if (!result.thermal.linear_solver.converged) {
            throw std::runtime_error("Planar photothermal thermal solve did not converge: " +
                                     result.thermal.linear_solver.message);
        }
    };
    switch (problem.projection) {
    case PlanarHeatProjection::ConsistentP1:
        result.deposited_heat = transfer ? transfer->project(
            result.optical.cell_absorptance,problem.irradiance_W_m2,true) : project_planar_absorption_p1_heat_3d(
            problem.thermal.mesh, problem.optical_planes_m, result.optical.cell_absorptance,
            problem.irradiance_W_m2, problem.aperture_m2);
        result.thermal = fem::solve_scalar_diffusion_3d_with_assembled_load(
            problem.thermal, result.deposited_heat.nodal_load_W, thermal_options);
        require_converged();
        result.thermal_power_audit = fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(
            problem.thermal, result.thermal.values, result.deposited_heat.nodal_load_W);
        break;
    case PlanarHeatProjection::CellAverage:
        result.deposited_heat = transfer ? transfer->project(
            result.optical.cell_absorptance,problem.irradiance_W_m2,false) : project_nonmatching_planar_absorption_heat_3d(
            problem.thermal.mesh, problem.optical_planes_m, result.optical.cell_absorptance,
            problem.irradiance_W_m2, problem.aperture_m2);
        {
            auto working = problem.thermal;
            if (base.empty()) {
                working.cell_source = result.deposited_heat.cell_density_W_m3;
            } else {
                for (std::size_t i = 0; i < n; ++i) {
                    working.cell_source[i] += result.deposited_heat.cell_density_W_m3[i];
                    if (!std::isfinite(working.cell_source[i])) {
                        throw std::overflow_error("Combined planar photothermal source exceeds range.");
                    }
                }
            }
            result.thermal = fem::solve_scalar_diffusion_3d(working, thermal_options);
            require_converged();
            result.thermal_power_audit = fem::evaluate_diffusion_energy_balance_3d(
                working, result.thermal.values);
        }
        break;
    default:
        throw std::invalid_argument("Unknown planar heat projection.");
    }
    return result;
}

} // namespace

PlanarPhotothermal3DResult solve_planar_photothermal_3d(
    const PlanarPhotothermal3DProblem& problem,
    const linalg::SolverOptions& thermal_options) {
    return solve_planar_at_permittivity(problem,problem.relative_permittivity,thermal_options);
}

PlanarThermoOptic3DResult solve_planar_thermo_optic_3d(
    const PlanarPhotothermal3DProblem& problem,
    std::span<const optics::Complex> d_epsilon_d_K,
    const PlanarThermoOptic3DOptions& options,
    const linalg::SolverOptions& thermal_options) {
    const auto positive_finite = [](double x) { return std::isfinite(x) && x > 0.0; };
    const auto finite_complex = [](const auto x) {
        return std::isfinite(x.real()) && std::isfinite(x.imag());
    };
    if (d_epsilon_d_K.size() != problem.relative_permittivity.size() ||
        !std::all_of(d_epsilon_d_K.begin(),d_epsilon_d_K.end(),finite_complex) ||
        !positive_finite(options.reference_temperature_K) ||
        !positive_finite(options.temperature_tolerance_K) ||
        !positive_finite(options.permittivity_tolerance) ||
        !positive_finite(options.relaxation) || options.relaxation > 1 ||
        options.max_iterations == 0) {
        throw std::invalid_argument("Invalid planar thermo-optic options or feedback law.");
    }
    std::optional<PlanarP1Transfer3D> transfer;
    if (options.reuse_transfer_geometry)
        transfer.emplace(problem.thermal.mesh,problem.optical_planes_m,problem.aperture_m2);
    PlanarThermoOptic3DResult out;
    const auto slabs = d_epsilon_d_K.size();
    out.slab_temperature_used_K.assign(slabs,options.reference_temperature_K);
    out.permittivity_used.resize(slabs);
    const auto epsilon_at = [&](std::size_t slab, double temperature) {
        const auto epsilon = problem.relative_permittivity[slab] +
            d_epsilon_d_K[slab]*(temperature-options.reference_temperature_K);
        if (!finite_complex(epsilon)) throw std::overflow_error("Planar permittivity overflow.");
        if (epsilon.imag() < 0)
            throw std::invalid_argument("Planar thermo-optic law produced optical gain.");
        return epsilon;
    };
    for (std::size_t n = 0; n < options.max_iterations; ++n) {
        for (std::size_t i = 0; i != slabs; ++i)
            out.permittivity_used[i] = epsilon_at(i,out.slab_temperature_used_K[i]);
        out.fields = solve_planar_at_permittivity(problem,out.permittivity_used,thermal_options,
            transfer ? &*transfer : nullptr);
        if (!std::all_of(out.fields.thermal.values.begin(),out.fields.thermal.values.end(),
                         positive_finite))
            throw std::invalid_argument("Planar thermo-optic temperatures must be positive Kelvin.");
        out.slab_temperature_solved_K = transfer ? transfer->average(out.fields.thermal.values) :
            average_planar_p1_field_3d(
            problem.thermal.mesh,problem.optical_planes_m,out.fields.thermal.values,problem.aperture_m2);
        out.max_temperature_defect_K = 0;
        out.max_permittivity_defect = 0;
        for (std::size_t i = 0; i != slabs; ++i) {
            const auto t = out.slab_temperature_solved_K[i];
            const auto delta = std::abs(epsilon_at(i,t)-out.permittivity_used[i]);
            if (!std::isfinite(delta)) throw std::overflow_error("Planar permittivity defect overflow.");
            out.max_temperature_defect_K = std::max(out.max_temperature_defect_K,
                std::abs(t-out.slab_temperature_used_K[i]));
            out.max_permittivity_defect = std::max(out.max_permittivity_defect,delta);
        }
        out.iterations = n+1;
        if (out.max_temperature_defect_K <= options.temperature_tolerance_K &&
            out.max_permittivity_defect <= options.permittivity_tolerance) {
            out.converged = true;
            break;
        }
        if (out.iterations != options.max_iterations) {
            for (std::size_t i = 0; i != slabs; ++i)
                out.slab_temperature_used_K[i] = std::lerp(
                    out.slab_temperature_used_K[i],out.slab_temperature_solved_K[i],options.relaxation);
        }
    }
    return out;
}

} // namespace toxal::physics
