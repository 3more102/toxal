#include "test_framework.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/fem/transient_heat_3d.hpp"
#include "toxal/physics/optical_helmholtz_power_audit.hpp"
#include "toxal/physics/photothermal_1d.hpp"
#include "toxal/physics/planar_absorption_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace toxal;
using physics::project_planar_absorption_heat_3d;
}

TOXAL_TEST(planar_absorption_nonuniform_slabs_preserve_each_power) {
    auto mesh = fem::make_box_mesh_3d(0,2,0,3,0,1,1,1,2).mesh;
    for (auto& node : mesh.nodes)
        if (node.z == 0.5) node.z = 0.25;
    const std::array planes{0.0,0.25,1.0};
    const std::array loss{0.125,0.625};
    const auto r = project_planar_absorption_heat_3d(mesh, planes, loss, 4.0, 6.0);
    TOXAL_REQUIRE_NEAR(r.incident_W,24.0,0.0);
    TOXAL_REQUIRE_NEAR(r.slab_power_W[0],3.0,0.0);
    TOXAL_REQUIRE_NEAR(r.slab_power_W[1],15.0,0.0);
    TOXAL_REQUIRE_NEAR(r.absorbed_W,18.0,0.0);
    for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
        const bool lower = std::all_of(mesh.elements[i].begin(), mesh.elements[i].end(),
            [&](const auto n) { return mesh.nodes[n].z <= planes[1]; });
        TOXAL_REQUIRE_NEAR(r.cell_density_W_m3[i],lower ? 2.0 : 10.0/3.0,1e-13);
    }
    const auto dark = project_planar_absorption_heat_3d(mesh, planes, loss, 0.0, 6.0);
    TOXAL_REQUIRE(dark.cell_density_W_m3 == std::vector<double>(mesh.elements.size(),0.0));
}

TOXAL_TEST(planar_absorption_rejects_wrong_aperture_crossing_and_gain) {
    const auto mesh = fem::make_box_mesh_3d(0,2,0,3,0,1,1,1,2).mesh;
    const std::array planes{0.0,0.5,1.0}, crossing{0.0,0.6,1.0};
    const auto rejects = [&](const auto& z, const auto& loss, double area) {
        try { (void)project_planar_absorption_heat_3d(mesh,z,loss,5.0,area); }
        catch (const std::invalid_argument&) { return true; }
        return false;
    };
    TOXAL_REQUIRE(rejects(planes,std::array{0.125,0.625},4.5));
    TOXAL_REQUIRE(rejects(crossing,std::array{0.125,0.625},6.0));
    TOXAL_REQUIRE(rejects(planes,std::array{-0.125,0.625},6.0));
    TOXAL_REQUIRE(rejects(planes,std::array{0.75,0.625},6.0));
    TOXAL_REQUIRE(rejects(std::array{0.0,0.5,0.5,1.0},std::array{0.1,0.1,0.1},6.0));
}

TOXAL_TEST(planar_helmholtz_absorption_drives_3d_heat_and_matches_independent_references) {
    constexpr std::size_t nz = 64;
    constexpr double length = 0x1p-20;
    constexpr double area = length*length;
    constexpr double wavelength = 1.5*length;
    constexpr double incident_flux = 5e8;
    constexpr double incident_index = 1.0, exit_index = 1.35;
    const auto box = fem::make_box_mesh_3d(0,length,0,length,0,length,6,6,4*nz);
    std::vector<double> z(nz+1), conductivity(nz);
    std::vector<optics::Complex> eps(nz);
    const std::array layers{optics::Layer{{1.7,0.0},length/2},
                            optics::Layer{{2.25,0.18},length/2}};
    for (std::size_t i = 0; i < nz; ++i) {
        z[i] = length*static_cast<double>(i)/static_cast<double>(nz);
        const auto n = layers[i < nz/2 ? 0u : 1u].index;
        eps[i] = n*n;
        conductivity[i] = i < nz/2 ? 1.2 : 2.1;
    }
    z.back() = length;
    const auto optical = optics::solve_helmholtz_1d(wavelength,incident_index,exit_index,z,eps);
    const auto stack = optics::normal_incidence_stack(wavelength,incident_index,exit_index,layers);
    const auto power = optics::audit_helmholtz_cell_power(wavelength,incident_index,z,eps,optical);
    const auto load = project_planar_absorption_heat_3d(box.mesh,z,optical.cell_absorptance,incident_flux,area);
    const auto reference = optics::solve_photothermal_1d(z,conductivity,optical,incident_flux,300.0,300.0);

    fem::ScalarDiffusion3DProblem thermal;
    thermal.mesh = box.mesh;
    thermal.cell_source = load.cell_density_W_m3;
    thermal.diffusivity = [](double,double,double zz) { return zz < length/2 ? 1.2 : 2.1; };
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](double plane) {
            return std::all_of(face.begin(),face.end(),[&](const auto i){ return box.mesh.nodes[i].z == plane; });
        };
        if (on(0.0) || on(length))
            thermal.dirichlet_faces.push_back({face,[](double,double,double){return 300.0;}});
    }
    linalg::SolverOptions options;
    options.relative_tolerance = 1e-13;
    options.max_iterations = 4000;
    options.preconditioner = linalg::PreconditionerType::IncompleteCholesky0;
    const auto result = fem::solve_scalar_diffusion_3d(thermal,options);
    const auto balance = fem::evaluate_diffusion_energy_balance_3d(thermal,result.values);
    double max_error = 0, peak = 0;
    for (std::size_t i = 0; i < thermal.mesh.nodes.size(); ++i) {
        const double position = thermal.mesh.nodes[i].z;
        const auto layer = std::min(nz-1,static_cast<std::size_t>(position/length*nz));
        const double distance = position-z[layer];
        const double exact_T = reference.temperature_K[layer] -
            distance*(reference.face_flux_W_m2[layer]+0.5*distance*reference.cell_heat_W_m3[layer])
                /conductivity[layer];
        max_error = std::max(max_error,std::abs(result.values[i]-exact_T));
        peak = std::max(peak,result.values[i]);
    }
    const double stack_absorbed_W = incident_flux*area*stack.absorptance;
    std::cout << std::setprecision(13) << "PLANAR_OPTICAL_THERMAL elements=" << box.mesh.elements.size()
              << " optical_W=" << load.absorbed_W << " independent_stack_W=" << stack_absorbed_W
              << " fem_generated_W=" << balance.generated_heat
              << " outward_W=" << balance.constraint_outward_heat
              << " peak_K=" << peak << " max_thermal_difference_K=" << max_error
              << " optical_interface_jump=" << power.max_interface_jump << '\n';
    TOXAL_REQUIRE(result.linear_solver.converged);
    TOXAL_REQUIRE(power.max_interface_jump < 1e-9);
    TOXAL_REQUIRE(std::abs(power.entrance_residual) < 1e-9);
    TOXAL_REQUIRE(std::abs(power.exit_residual) < 1e-9);
    TOXAL_REQUIRE_NEAR(load.absorbed_W,stack_absorbed_W,0.003*stack_absorbed_W);
    TOXAL_REQUIRE_NEAR(balance.generated_heat,load.absorbed_W,1e-14);
    TOXAL_REQUIRE_NEAR(balance.constraint_outward_heat,load.absorbed_W,1e-13);
    TOXAL_REQUIRE_NEAR(peak,*std::max_element(reference.temperature_K.begin(),reference.temperature_K.end()),0.03);
    TOXAL_REQUIRE(max_error < 0.03);
    for (std::size_t i = 0; i < nz/2; ++i)
        TOXAL_REQUIRE_NEAR(load.slab_power_W[i],0.0,0.0);
}

TOXAL_TEST(planar_absorption_pulse_conserves_insulated_3d_temperature_mean) {
    constexpr double length = 0x1p-20;
    constexpr double area = length*length, volume = area*length;
    constexpr double T0 = 300.0, capacity = 1.6e6, flux = 5e8;
    constexpr double dt = 2e-8;
    constexpr std::size_t on_steps = 5, off_steps = 10;
    const std::array planes{0.0,length/2,length};
    const std::array fractions{0.125,0.375};
    fem::TransientHeat3DProblem thermal;
    thermal.diffusion.mesh = fem::make_box_mesh_3d(0,length,0,length,0,length,2,2,8).mesh;
    thermal.diffusion.diffusivity = [](double,double,double){ return 1.2; };
    thermal.volumetric_capacity = [](double,double,double){ return capacity; };
    thermal.initial_temperature.assign(thermal.diffusion.mesh.nodes.size(),T0);
    const auto load = project_planar_absorption_heat_3d(thermal.diffusion.mesh,planes,fractions,flux,area);
    thermal.diffusion.cell_source = load.cell_density_W_m3;

    fem::TransientHeat3DOptions opt;
    opt.scheme = fem::TransientHeat3DScheme::CrankNicolson;
    opt.time_step = dt;
    opt.steps = on_steps;
    opt.solver_options.relative_tolerance = 1e-13;
    opt.solver_options.absolute_tolerance = 1e-21;
    opt.solver_options.preconditioner = linalg::PreconditionerType::IncompleteCholesky0;
    const auto pulse = fem::solve_transient_heat_3d(thermal,opt);
    thermal.initial_temperature = pulse.temperature;
    thermal.diffusion.cell_source.clear();
    opt.start_time = pulse.final_time;
    opt.steps = off_steps;
    const auto dark = fem::solve_transient_heat_3d(thermal,opt);

    // The structured box tetrahedra in this fixture have equal volumes.
    // The exact integral of each linear temperature shape is its vertex
    // average times the volume, independent of the solver's energy ledger.
    const auto mean = [&](const auto& T) {
        long double sum = 0;
        for (const auto& tet : thermal.diffusion.mesh.elements)
            for (const auto i : tet) sum += T[i];
        return static_cast<double>(sum/(4*thermal.diffusion.mesh.elements.size()));
    };
    const double prescribed_W = flux*area*(fractions[0]+fractions[1]);
    const double exact_energy = prescribed_W*dt*on_steps;
    const double exact_mean = T0+exact_energy/(capacity*volume);
    const double peak_on = *std::max_element(pulse.temperature.begin(),pulse.temperature.end());
    const double peak_off = *std::max_element(dark.temperature.begin(),dark.temperature.end());
    std::cout << std::setprecision(13) << "PLANAR_HEAT_PULSE energy_J=" << exact_energy
              << " analytical_mean_K=" << exact_mean << " end_pulse_mean_K=" << mean(pulse.temperature)
              << " dark_mean_K=" << mean(dark.temperature) << " end_pulse_peak_K=" << peak_on
              << " dark_peak_K=" << peak_off << '\n';
    TOXAL_REQUIRE(pulse.diagnostics.size() == on_steps);
    TOXAL_REQUIRE(dark.diagnostics.size() == off_steps);
    for (const auto& step : pulse.diagnostics) {
        TOXAL_REQUIRE_NEAR(step.source_energy,prescribed_W*dt,1e-23);
        TOXAL_REQUIRE_NEAR(step.balance_residual,0.0,5e-21);
    }
    for (const auto& step : dark.diagnostics) {
        TOXAL_REQUIRE_NEAR(step.source_energy,0.0,0.0);
        TOXAL_REQUIRE_NEAR(step.balance_residual,0.0,5e-21);
    }
    TOXAL_REQUIRE_NEAR(mean(pulse.temperature),exact_mean,2e-8);
    TOXAL_REQUIRE_NEAR(mean(dark.temperature),exact_mean,2e-8);
    TOXAL_REQUIRE(peak_on > peak_off && peak_off > exact_mean);
}

TOXAL_TEST(nonmatching_planar_heat_matches_analytic_element_overlap) {
    using physics::project_nonmatching_planar_absorption_heat_3d;
    const auto mesh = fem::make_box_mesh_3d(0,2,0,3,0,1,1,1,1).mesh;
    const std::array planes{0.0,0.125,0.625,1.0};
    const std::array loss{0.125,0.375,0.25};
    const auto load = project_nonmatching_planar_absorption_heat_3d(mesh,planes,loss,4.0,6.0);
    const std::array densities{4.0,3.0,8.0/3.0};
    const auto below = [](unsigned top, double z) {
        // Uniform tetrahedral barycentric coordinates, with the height
        // equal to the sum of top-vertex coordinates: beta CDFs.
        switch (top) {
            case 1: return 1.0 - (1-z)*(1-z)*(1-z);
            case 2: return z*z*(3-2*z);
            case 3: return z*z*z;
            default: throw std::logic_error("invalid structured reference tetrahedron");
        }
    };
    std::array<unsigned, 4> counts{};
    double integrated = 0;
    for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
        unsigned top = 0;
        for (const auto vertex : mesh.elements[i]) top += mesh.nodes[vertex].z == 1.0;
        ++counts.at(top);
        double expected = 0;
        for (std::size_t j = 0; j < densities.size(); ++j)
            expected += densities[j]*(below(top, planes[j+1])-below(top, planes[j]));
        TOXAL_REQUIRE_NEAR(load.cell_density_W_m3[i], expected, 1e-14);
        // Each of the six tetrahedra has volume 1 m^3.
        integrated += load.cell_density_W_m3[i];
    }
    TOXAL_REQUIRE(counts[1] > 0 && counts[2] > 0 && counts[3] > 0);
    TOXAL_REQUIRE_NEAR(integrated,18.0,1e-14);
    TOXAL_REQUIRE_NEAR(load.absorbed_W,18.0,1e-14);
}

TOXAL_TEST(nonmatching_planar_heat_respects_aligned_path_and_geometry_guards) {
    using physics::project_nonmatching_planar_absorption_heat_3d;
    const auto mesh = fem::make_box_mesh_3d(0,2,0,3,0,1,1,1,2).mesh;
    const std::array z{0.0,0.5,1.0};
    const std::array f{0.125,0.625};
    const auto strict = project_planar_absorption_heat_3d(mesh,z,f,4.0,6.0);
    const auto projected = project_nonmatching_planar_absorption_heat_3d(mesh,z,f,4.0,6.0);
    TOXAL_REQUIRE(strict.cell_density_W_m3 == projected.cell_density_W_m3);
    const auto zero = project_nonmatching_planar_absorption_heat_3d(
        mesh,std::array{0.0,0.25,1.0},f,0.0,6.0);
    TOXAL_REQUIRE(zero.cell_density_W_m3 == std::vector<double>(mesh.elements.size(),0.0));
    const auto rejects = [&](const auto& planes, double area) {
        try { (void)project_nonmatching_planar_absorption_heat_3d(mesh,planes,f,1.0,area); }
        catch (const std::invalid_argument&) { return true; }
        return false;
    };
    TOXAL_REQUIRE(rejects(std::array{0.0,0.25,1.0}, 5.0));
    TOXAL_REQUIRE(rejects(std::array{0.0,0.25,0.99}, 6.0));
    TOXAL_REQUIRE(rejects(std::array{-0.25,0.5,1.0}, 6.0));
    TOXAL_REQUIRE(rejects(std::array{0.0,0.0,1.0}, 6.0));
}

TOXAL_TEST(nonmatching_planar_heat_closes_steady_power_and_converges_to_reference) {
    using physics::project_nonmatching_planar_absorption_heat_3d;
    constexpr double flux = 8.0, area = 6.0, k = 2.0;
    const std::array z{0.0,0.375,0.8125,1.0};
    const std::array absorption{0.125,0.625,0.125};
    const double reference_power = flux * area * 0.875;
    // Solve −k T''=q(z), with zero temperature rise at both ends, by integrating the prescribed
    // continuous planar source twice. The lateral walls are insulated.
    const auto potential = [&](double zz) {
        double value = 0;
        for (std::size_t j = 0; j < absorption.size(); ++j) {
            const double a = std::max(zz-z[j], 0.0);
            const double b = std::max(zz-z[j+1], 0.0);
            const auto q = flux * absorption[j]/(z[j+1]-z[j]);
            value += 0.5*q*(a*a-b*b)/k;
        }
        return value;
    };
    double previous = 0;
    for (const auto nz : {17u,33u,65u}) {
        const auto transverse = (nz-1)/8;
        const auto box = fem::make_box_mesh_3d(0,2,0,3,0,1,transverse,transverse,nz);
        fem::ScalarDiffusion3DProblem thermal;
        thermal.mesh = box.mesh;
        thermal.diffusivity = [](double,double,double) { return k; };
        const auto load = project_nonmatching_planar_absorption_heat_3d(box.mesh,z,absorption,flux,area);
        thermal.cell_source = load.cell_density_W_m3;
        for (const auto& face : box.boundary_faces) {
            const auto on = [&](double plane) {
                return std::all_of(face.begin(),face.end(),[&](const auto i) {
                    return box.mesh.nodes[i].z == plane;
                });
            };
            if (on(0.0) || on(1.0))
                thermal.dirichlet_faces.push_back({face,[](double,double,double){return 0.0;}});
        }
        linalg::SolverOptions options{4000,1e-13,1e-14,
            linalg::PreconditionerType::IncompleteCholesky0};
        const auto solved = fem::solve_scalar_diffusion_3d(thermal,options);
        TOXAL_REQUIRE(solved.linear_solver.converged);
        const auto balance = fem::evaluate_diffusion_energy_balance_3d(thermal,solved.values);
        TOXAL_REQUIRE_NEAR(balance.generated_heat,reference_power,5e-11);
        TOXAL_REQUIRE_NEAR(balance.constraint_outward_heat,reference_power,5e-9);
        double error = 0.0;
        for (std::size_t i = 0; i < box.mesh.nodes.size(); ++i) {
            const double zz = box.mesh.nodes[i].z;
            const double exact = zz*potential(1.0)-potential(zz);
            error = std::max(error,std::abs(solved.values[i]-exact));
        }
        std::cout << std::setprecision(13) << "NONMATCHING_PLANAR_HEAT cells=" << box.mesh.elements.size()
                  << " generated_W=" << balance.generated_heat
                  << " removed_W=" << balance.constraint_outward_heat
                  << " max_temperature_error_K=" << error << '\n';
        if (previous > 0) TOXAL_REQUIRE(error < 0.75 * previous);
        previous = error;
    }
    TOXAL_REQUIRE(previous < 5e-3);
}

TOXAL_TEST(nonmatching_planar_heat_preserves_individual_slab_power_on_skewed_mesh) {
    using physics::project_nonmatching_planar_absorption_heat_3d;
    auto mesh = fem::make_box_mesh_3d(0,1,0,1,0,1,3,3,3).mesh;
    for (auto& node : mesh.nodes) {
        if (node.z > 0.0 && node.z < 1.0)
            node.z += (node.x + 0.2*node.y - 0.6)/16;
    }
    const std::array z{0.0,0.01,0.25,0.333,0.43,0.89,1.0};
    const auto volume = [&](const auto& element) {
        const auto& a = mesh.nodes[element[0]];
        const auto displacement = [&](std::size_t local) {
            const auto& p = mesh.nodes[element[local]];
            return std::array{
                static_cast<long double>(p.x)-a.x,
                static_cast<long double>(p.y)-a.y,
                static_cast<long double>(p.z)-a.z};
        };
        const auto u = displacement(1), v = displacement(2), w = displacement(3);
        return std::abs(u[0]*(v[1]*w[2]-v[2]*w[1]) -
                        u[1]*(v[0]*w[2]-v[2]*w[0]) +
                        u[2]*(v[0]*w[1]-v[1]*w[0]))/6.0L;
    };
    for (std::size_t slab = 0; slab + 1 < z.size(); ++slab) {
        std::array<double,z.size()-1> loss{};
        loss[slab] = 0.25;
        const auto mapped = project_nonmatching_planar_absorption_heat_3d(mesh,z,loss,4.0,1.0);
        long double integral = 0;
        for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
            TOXAL_REQUIRE(mapped.cell_density_W_m3[i] >= 0);
            integral += volume(mesh.elements[i])*mapped.cell_density_W_m3[i];
        }
        TOXAL_REQUIRE_NEAR(integral,1.0,1e-12);
    }
}

TOXAL_TEST(planar_p1_projection_matches_independent_nodal_shape_integrals) {
    const auto mesh = fem::make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
    constexpr double lo = 0.125, hi = 0.625, slab_power = 2.0;
    const auto projected = physics::project_planar_absorption_p1_heat_3d(
        mesh, std::array{0.0,lo,hi,1.0}, std::array{0.0,0.5,0.0}, 4.0, 1.0);
    std::vector<double> expected(mesh.nodes.size());
    const double mid = (lo+hi)/2, half = (hi-lo)/2;
    for (const auto& tet : mesh.elements) {
        unsigned top = 0;
        for (const auto node : tet) top += mesh.nodes[node].z == 1.0;
        TOXAL_REQUIRE(top >= 1 && top <= 3);
        for (const double z : {mid-half/std::sqrt(3.0),mid+half/std::sqrt(3.0)}) {
            // Slice density of z is Beta(top,4-top). Conditional barycentric
            // means distribute z over the upper vertices, and 1-z over lower.
            const double beta = top == 1 ? 3*(1-z)*(1-z) : top == 2 ? 6*z*(1-z) : 3*z*z;
            for (const auto node : tet) {
                const double lambda = mesh.nodes[node].z == 1.0 ? z/top : (1-z)/(4-top);
                // Two-point Gauss integrates these cubic products exactly.
                expected[node] += (slab_power/(hi-lo))*(1.0/6.0)*half*beta*lambda;
            }
        }
    }
    TOXAL_REQUIRE(projected.nodal_load_W.size() == expected.size());
    double moment_z = 0.0;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        TOXAL_REQUIRE_NEAR(projected.nodal_load_W[i],expected[i],1e-14);
        moment_z += mesh.nodes[i].z*projected.nodal_load_W[i];
    }
    TOXAL_REQUIRE_NEAR(moment_z,slab_power*mid,1e-14);
}

TOXAL_TEST(planar_p1_projection_preserves_xyz_moments_on_skewed_mesh) {
    auto mesh = fem::make_box_mesh_3d(0,1,0,1,0,1,3,3,3).mesh;
    for (auto& node : mesh.nodes) {
        if (node.z > 0.0 && node.z < 1.0)
            node.z += (node.x + 0.2*node.y - 0.6)/16;
    }
    const std::array planes{0.0,0.06,0.43,0.81,1.0};
    for (std::size_t slab = 0; slab + 1 < planes.size(); ++slab) {
        std::array<double,planes.size()-1> fraction{};
        fraction[slab] = 0.5;
        const auto result = physics::project_planar_absorption_p1_heat_3d(mesh,planes,fraction,2.0,1.0);
        std::array<double,4> integral{};
        for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
            const auto node = mesh.nodes[i];
            const double w = result.nodal_load_W[i];
            TOXAL_REQUIRE(w >= 0.0);
            integral[0] += w;
            integral[1] += w*node.x;
            integral[2] += w*node.y;
            integral[3] += w*node.z;
        }
        TOXAL_REQUIRE_NEAR(integral[0],1.0,1e-12);
        TOXAL_REQUIRE_NEAR(integral[1],0.5,1e-12);
        TOXAL_REQUIRE_NEAR(integral[2],0.5,1e-12);
        TOXAL_REQUIRE_NEAR(integral[3],(planes[slab]+planes[slab+1])/2,1e-12);
    }
}
