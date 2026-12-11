#include "test_framework.hpp"
#include "toxal/physics/thermo_optic_3d.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace {
using namespace toxal::fem;
using namespace toxal::physics;

Photothermal3DProblem plate(double loss, double amplitude) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    Photothermal3DProblem problem;
    problem.thermal.mesh = box.mesh;
    problem.thermal.cell_diffusivity.assign(box.mesh.elements.size(), 4.0);
    problem.thermal.cell_source.assign(box.mesh.elements.size(), 7.0);
    problem.thermal.source = [](double,double,double) { return 3.0; };
    problem.vacuum_wavenumber = 2.3;
    problem.pec_on_exterior = false;

    const std::complex<double> epsilon(2.0, loss);
    problem.optical_materials.assign(box.mesh.elements.size(), {epsilon, 1.0});
    ComplexVector3D source{};
    source[0] = -problem.vacuum_wavenumber * problem.vacuum_wavenumber *
        epsilon * amplitude;
    problem.optical_cell_sources.assign(box.mesh.elements.size(), source);

    for (const auto& face : box.boundary_faces) {
        const auto on_x = [&](double x) {
            return std::all_of(face.begin(), face.end(),
                [&](std::size_t node) { return box.mesh.nodes[node].x == x; });
        };
        if (on_x(0.0) || on_x(1.0)) {
            problem.thermal.dirichlet_faces.push_back(
                {face, [](double,double,double) { return 300.0; }});
        }
    }
    return problem;
}

ThermoOptic3DProblem thermo_optic_problem(const Photothermal3DProblem& base) {
    ThermoOptic3DProblem problem;
    problem.photothermal = base;
    problem.d_relative_permittivity_d_temperature.assign(
        base.thermal.mesh.elements.size(), {0.0, 0.0});
    problem.reference_temperature_kelvin = 300.0;
    problem.relaxation_factor = 1.0;
    problem.temperature_tolerance_kelvin = 1e-8;
    problem.relative_absorbed_power_tolerance = 1e-8;
    problem.max_iterations = 50;
    return problem;
}

toxal::linalg::GmresOptions accurate_optical_options() {
    toxal::linalg::GmresOptions options;
    options.restart = 100;
    options.solver.max_iterations = 1000;
    options.solver.relative_tolerance = 1e-12;
    return options;
}
}

TOXAL_TEST(thermo_optic_zero_slope_matches_one_way_photothermal) {
    const auto base = plate(0.6, 100.0);
    const auto reference = solve_one_way_photothermal_3d(base, accurate_optical_options());
    const auto problem = thermo_optic_problem(base);
    const auto result = solve_thermo_optic_3d(problem, accurate_optical_options());

    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.history.size() == 2);
    TOXAL_REQUIRE(result.photothermal.optical_solution.diagnostics.converged);
    TOXAL_REQUIRE(result.photothermal.thermal_solution.linear_solver.converged);
    TOXAL_REQUIRE_NEAR(result.photothermal.total_absorbed_power_watts,
                      reference.total_absorbed_power_watts, 1e-9);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.signed_balance_defect, 0.0, 1e-6);
    TOXAL_REQUIRE(result.photothermal.thermal_solution.values.size() ==
                 reference.thermal_solution.values.size());
    for (std::size_t i = 0; i < reference.thermal_solution.values.size(); ++i) {
        TOXAL_REQUIRE_NEAR(result.photothermal.thermal_solution.values[i],
                          reference.thermal_solution.values[i], 1e-9);
    }
    for (std::size_t i = 0; i < result.optical_materials.size(); ++i) {
        TOXAL_REQUIRE_NEAR(result.optical_materials[i].relative_permittivity.real(), 2.0, 1e-14);
        TOXAL_REQUIRE_NEAR(result.optical_materials[i].relative_permittivity.imag(), 0.6, 1e-14);
    }
}

TOXAL_TEST(thermo_optic_temperature_feedback_converges_with_energy_balance) {
    const auto base = plate(0.6, 100.0);
    auto problem = thermo_optic_problem(base);
    problem.d_relative_permittivity_d_temperature.assign(
        base.thermal.mesh.elements.size(), {1e-3, 2e-4});
    problem.relaxation_factor = 0.5;
    problem.temperature_tolerance_kelvin = 1e-7;
    problem.relative_absorbed_power_tolerance = 1e-7;
    problem.max_iterations = 80;

    const auto result = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.history.size() > 2);
    TOXAL_REQUIRE(result.history.back().max_temperature_residual_kelvin <=
                 problem.temperature_tolerance_kelvin);
    TOXAL_REQUIRE(result.history.back().relative_absorbed_power_change <=
                 problem.relative_absorbed_power_tolerance);
    TOXAL_REQUIRE(result.photothermal.total_absorbed_power_watts > 0.0);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.signed_balance_defect, 0.0, 1e-6);

    const auto& temperatures = result.photothermal.thermal_solution.values;
    for (std::size_t cell = 0; cell < base.thermal.mesh.elements.size(); ++cell) {
        double mean_temperature = 0.0;
        for (const auto node : base.thermal.mesh.elements[cell]) {
            mean_temperature += 0.25 * temperatures[node];
        }
        const auto expected = base.optical_materials[cell].relative_permittivity +
            problem.d_relative_permittivity_d_temperature[cell] *
                (mean_temperature - problem.reference_temperature_kelvin);
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.real(),
                          expected.real(), 1e-9);
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.imag(),
                          expected.imag(), 1e-9);
    }
}

TOXAL_TEST(thermo_optic_reports_nonconvergence_and_rejects_bad_cell_data) {
    const auto base = plate(0.6, 100.0);
    auto problem = thermo_optic_problem(base);
    problem.max_iterations = 1;
    const auto incomplete = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(!incomplete.converged);
    TOXAL_REQUIRE(incomplete.history.size() == 1);
    TOXAL_REQUIRE(incomplete.history.front().relative_absorbed_power_change > 0.0);

    problem.d_relative_permittivity_d_temperature.pop_back();
    bool rejected = false;
    try {
        (void)solve_thermo_optic_3d(problem, accurate_optical_options());
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}


TOXAL_TEST(thermo_optic_manufactured_nonzero_temperature_shift_matches_exact_absorption) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    Photothermal3DProblem base;
    base.thermal.mesh = box.mesh;
    base.thermal.cell_diffusivity.assign(box.mesh.elements.size(), 4.0);
    for (std::size_t node = 0; node < box.mesh.nodes.size(); ++node) {
        base.thermal.dirichlet_constraints.push_back({node, 320.0});
    }

    constexpr double k0 = 2.3;
    constexpr double amplitude = 100.0;
    constexpr double c = 299792458.0;
    constexpr double eps0 = 8.8541878128e-12;
    const std::complex<double> epsilon_reference(2.0, 0.6);
    const std::complex<double> slope(1e-3, 2e-4);
    const auto epsilon_target = epsilon_reference + slope * 20.0;

    base.vacuum_wavenumber = k0;
    base.pec_on_exterior = false;
    base.optical_materials.assign(box.mesh.elements.size(), {epsilon_reference, 1.0});
    ComplexVector3D source{};
    // Manufacture a uniform E=(100,0,0) field for the updated permittivity:
    // curl(curl(E)) - k0^2 * epsilon_target * E = source.
    source[0] = -k0 * k0 * epsilon_target * amplitude;
    base.optical_cell_sources.assign(box.mesh.elements.size(), source);

    ThermoOptic3DProblem problem;
    problem.photothermal = base;
    problem.d_relative_permittivity_d_temperature.assign(
        box.mesh.elements.size(), slope);
    problem.reference_temperature_kelvin = 300.0;
    problem.relaxation_factor = 1.0;
    problem.temperature_tolerance_kelvin = 1e-10;
    problem.relative_absorbed_power_tolerance = 1e-10;
    problem.max_iterations = 4;

    const auto result = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.history.size() == 2);
    TOXAL_REQUIRE(result.history.front().relative_absorbed_power_change > 0.99);
    TOXAL_REQUIRE_NEAR(result.history.back().relative_absorbed_power_change, 0.0, 1e-12);

    const double expected_density =
        0.5 * k0 * c * eps0 * epsilon_target.imag() * amplitude * amplitude;
    TOXAL_REQUIRE_NEAR(result.photothermal.total_absorbed_power_watts,
                      expected_density, 1e-7);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.generated_heat,
                      expected_density, 1e-7);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.constraint_outward_heat,
                      expected_density, 1e-6);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.signed_balance_defect,
                      0.0, 1e-6);

    TOXAL_REQUIRE(result.photothermal.thermal_solution.values.size() == box.mesh.nodes.size());
    for (double temperature : result.photothermal.thermal_solution.values) {
        TOXAL_REQUIRE_NEAR(temperature, 320.0, 1e-12);
    }
    for (std::size_t cell = 0; cell < box.mesh.elements.size(); ++cell) {
        const double volume = make_nedelec_tetrahedron_3d(box.mesh, cell).volume;
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.real(),
                          epsilon_target.real(), 1e-12);
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.imag(),
                          epsilon_target.imag(), 1e-12);
        TOXAL_REQUIRE_NEAR(result.photothermal.absorbed_power_density[cell],
                          expected_density, 1e-7);
        TOXAL_REQUIRE_NEAR(result.photothermal.absorbed_power_per_cell[cell],
                          expected_density * volume, 1e-7);
    }
}


TOXAL_TEST(thermo_optic_material_closure_prevents_premature_convergence) {
    const auto base = plate(0.6, 100.0);
    auto problem = thermo_optic_problem(base);
    problem.d_relative_permittivity_d_temperature.assign(
        base.thermal.mesh.elements.size(), {1e-3, 2e-4});
    // Deliberately loose legacy convergence controls isolate the new gate.
    problem.temperature_tolerance_kelvin = 1e6;
    problem.relative_absorbed_power_tolerance = 1.0;
    problem.permittivity_tolerance = 1e-10;
    problem.max_iterations = 1;

    const auto incomplete = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(!incomplete.converged);
    TOXAL_REQUIRE(incomplete.history.size() == 1);
    TOXAL_REQUIRE(incomplete.history.back().max_temperature_residual_kelvin <=
                 problem.temperature_tolerance_kelvin);
    TOXAL_REQUIRE(incomplete.history.back().relative_absorbed_power_change <=
                 problem.relative_absorbed_power_tolerance);
    TOXAL_REQUIRE(incomplete.history.back().max_permittivity_residual >
                 problem.permittivity_tolerance);

    problem.relaxation_factor = 0.5;
    problem.max_iterations = 100;
    const auto result = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.history.size() > 1);
    TOXAL_REQUIRE(result.history.back().max_permittivity_residual <=
                 problem.permittivity_tolerance);
    double independent_defect = 0.0;
    for (std::size_t cell = 0; cell < base.thermal.mesh.elements.size(); ++cell) {
        double cell_temperature = 0.0;
        for (const auto node : base.thermal.mesh.elements[cell]) {
            cell_temperature += 0.25 * result.photothermal.thermal_solution.values[node];
        }
        const auto expected = base.optical_materials[cell].relative_permittivity +
            problem.d_relative_permittivity_d_temperature[cell] *
                (cell_temperature - problem.reference_temperature_kelvin);
        independent_defect = std::max(independent_defect,
            std::abs(expected - result.optical_materials[cell].relative_permittivity));
    }
    TOXAL_REQUIRE(independent_defect <= problem.permittivity_tolerance);
    TOXAL_REQUIRE_NEAR(independent_defect,
                      result.history.back().max_permittivity_residual, 1e-14);
}

TOXAL_TEST(thermo_optic_rejects_nonpositive_material_closure_tolerance) {
    auto problem = thermo_optic_problem(plate(0.6, 100.0));
    problem.permittivity_tolerance = 0.0;
    bool rejected = false;
    try {
        (void)solve_thermo_optic_3d(problem, accurate_optical_options());
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}


namespace {
void check_affine_heterogeneous_patch(bool allow_feedback, std::size_t intervals = 2) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,intervals,intervals,intervals);
    Photothermal3DProblem base;
    base.thermal.mesh = box.mesh;
    const auto n = box.mesh.elements.size();
    base.thermal.cell_diffusivity.assign(n, 4.0);
    constexpr double k0 = 2.3;
    constexpr double amplitude = 100.0;
    constexpr double c = 299792458.0;
    constexpr double eps0 = 8.8541878128e-12;
    base.vacuum_wavenumber = k0;
    base.pec_on_exterior = false;
    const auto temperature = [](double x, double y, double z) {
        return 310.0 + 12.0*x - 4.0*y + 8.0*z;
    };
    for (std::size_t node = 0; node < box.mesh.nodes.size(); ++node) {
        const auto& p = box.mesh.nodes[node];
        const bool boundary = p.x == 0.0 || p.x == 1.0 ||
            p.y == 0.0 || p.y == 1.0 || p.z == 0.0 || p.z == 1.0;
        if (!allow_feedback || boundary) {
            base.thermal.dirichlet_constraints.push_back(
                {node, temperature(p.x, p.y, p.z)});
        }
    }

    ThermoOptic3DProblem problem;
    std::vector<std::complex<double>> expected_materials;
    std::vector<double> expected_density;
    double expected_total = 0.0;
    for (std::size_t cell = 0; cell < n; ++cell) {
        // Two alternating material laws make index/order errors observable.
        const bool a = cell % 2 == 0;
        const std::complex<double> reference = a ?
            std::complex<double>(2.0, 0.35) : std::complex<double>(3.0, 0.65);
        const std::complex<double> slope = a ?
            std::complex<double>(0.002, 0.001) : std::complex<double>(-0.003, 0.002);
        base.optical_materials.push_back({reference, 1.0});
        problem.d_relative_permittivity_d_temperature.push_back(slope);
        double x = 0.0, y = 0.0, z = 0.0;
        for (const auto node : box.mesh.elements[cell]) {
            const auto& p = box.mesh.nodes[node];
            x += 0.25*p.x;
            y += 0.25*p.y;
            z += 0.25*p.z;
        }
        const auto epsilon = reference + slope*(temperature(x,y,z) - 300.0);
        expected_materials.push_back(epsilon);
        ComplexVector3D source{};
        source[0] = -k0*k0*epsilon*amplitude;
        base.optical_cell_sources.push_back(source);
        const double q = 0.5*k0*c*eps0*epsilon.imag()*amplitude*amplitude;
        expected_density.push_back(q);
        if (allow_feedback) {
            // At the manufactured solution this sink cancels optical heating,
            // leaving the affine temperature harmonic in the interior.
            base.thermal.cell_source.push_back(-q);
        }
        // Independent determinant of the three vertex differences.
        const auto& ids = box.mesh.elements[cell];
        const auto& p0 = box.mesh.nodes[ids[0]];
        const auto& p1 = box.mesh.nodes[ids[1]];
        const auto& p2 = box.mesh.nodes[ids[2]];
        const auto& p3 = box.mesh.nodes[ids[3]];
        const double ax=p1.x-p0.x, ay=p1.y-p0.y, az=p1.z-p0.z;
        const double bx=p2.x-p0.x, by=p2.y-p0.y, bz=p2.z-p0.z;
        const double cx=p3.x-p0.x, cy=p3.y-p0.y, cz=p3.z-p0.z;
        const double volume = std::abs(ax*(by*cz-bz*cy) -
            ay*(bx*cz-bz*cx) + az*(bx*cy-by*cx))/6.0;
        expected_total += q*volume;
    }
    problem.photothermal = base;
    problem.reference_temperature_kelvin = 300.0;
    problem.relaxation_factor = allow_feedback ? 0.7 : 1.0;
    problem.temperature_tolerance_kelvin = 1e-10;
    problem.relative_absorbed_power_tolerance = 1e-10;
    problem.max_iterations = allow_feedback ? 80 : 4;
    auto optical = accurate_optical_options();
    if (intervals > 2) {
        // Keep the residual tolerance and restart window; the larger case
        // needs a larger cap on total Arnoldi steps.
        optical.solver.max_iterations = 3000;
    }
    const auto result = solve_thermo_optic_3d(problem, optical);

    TOXAL_REQUIRE(result.converged);
    if (allow_feedback) {
        TOXAL_REQUIRE(result.history.size() > 2);
        // The initial heat-only solution differs measurably from the coupled one.
        TOXAL_REQUIRE(result.history.front().max_temperature_residual_kelvin > 1e-3);
        TOXAL_REQUIRE(result.history.back().max_temperature_residual_kelvin <=
                     problem.temperature_tolerance_kelvin);
        TOXAL_REQUIRE(result.history.back().max_permittivity_residual <=
                     problem.permittivity_tolerance);
    } else {
        TOXAL_REQUIRE(result.history.size() == 2);
    }
    TOXAL_REQUIRE(result.optical_materials.size() == n);
    TOXAL_REQUIRE(result.photothermal.absorbed_power_density.size() == n);
    TOXAL_REQUIRE_NEAR(result.photothermal.total_absorbed_power_watts, expected_total, 1e-7);
    const double expected_net_heat = allow_feedback ? 0.0 : expected_total;
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.generated_heat,
                      expected_net_heat, 1e-7);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.constraint_outward_heat,
                      expected_net_heat, 1e-6);
    TOXAL_REQUIRE_NEAR(result.photothermal.thermal_balance.signed_balance_defect, 0.0, 1e-6);
    TOXAL_REQUIRE(result.photothermal.thermal_solution.values.size() == box.mesh.nodes.size());
    for (std::size_t node = 0; node < box.mesh.nodes.size(); ++node) {
        const auto& p = box.mesh.nodes[node];
        TOXAL_REQUIRE_NEAR(result.photothermal.thermal_solution.values[node],
                          temperature(p.x,p.y,p.z), 1e-12);
    }
    for (std::size_t cell = 0; cell < n; ++cell) {
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.real(),
                          expected_materials[cell].real(), 1e-12);
        TOXAL_REQUIRE_NEAR(result.optical_materials[cell].relative_permittivity.imag(),
                          expected_materials[cell].imag(), 1e-12);
        TOXAL_REQUIRE_NEAR(result.photothermal.absorbed_power_density[cell],
                          expected_density[cell], 1e-7);
        TOXAL_REQUIRE(problem.photothermal.optical_materials[cell].relative_permittivity ==
                     base.optical_materials[cell].relative_permittivity);
    }
}
} // namespace

TOXAL_TEST(thermo_optic_affine_temperature_heterogeneous_cell_patch) {
    check_affine_heterogeneous_patch(false);
}

TOXAL_TEST(thermo_optic_heterogeneous_two_way_feedback_matches_manufactured_field) {
    check_affine_heterogeneous_patch(true);
}


TOXAL_TEST(thermo_optic_heterogeneous_two_way_feedback_refined_mesh_matches_reference) {
    check_affine_heterogeneous_patch(true, 4);
}

// The optical field remains of ordinary magnitude; only dielectric loss
// is tiny. This isolates the outer convergence criterion from Krylov scaling.
TOXAL_TEST(thermo_optic_weak_absorption_requires_relative_power_convergence) {
    const auto base = plate(1e-45, 100.0);
    auto problem = thermo_optic_problem(base);
    problem.max_iterations = 1;
    const auto incomplete = solve_thermo_optic_3d(problem, accurate_optical_options());

    const double power = incomplete.photothermal.total_absorbed_power_watts;
    TOXAL_REQUIRE(power > 0.0);
    TOXAL_REQUIRE(power < 1e-38);
    TOXAL_REQUIRE(incomplete.history.size() == 1);
    TOXAL_REQUIRE(incomplete.history.front().max_temperature_residual_kelvin <=
                 problem.temperature_tolerance_kelvin);
    TOXAL_REQUIRE_NEAR(incomplete.history.front().relative_absorbed_power_change,
                      1.0, 1e-14);
    TOXAL_REQUIRE(!incomplete.converged);

    problem.max_iterations = 2;
    const auto complete = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(complete.converged);
    TOXAL_REQUIRE(complete.history.size() == 2);
    TOXAL_REQUIRE_NEAR(complete.history.back().relative_absorbed_power_change,
                      0.0, 1e-14);
    constexpr double c = 299792458.0;
    constexpr double eps0 = 8.8541878128e-12;
    const double expected = 0.5 * base.vacuum_wavenumber * c * eps0 *
        1e-45 * 100.0 * 100.0;
    TOXAL_REQUIRE_NEAR(complete.photothermal.total_absorbed_power_watts / expected,
                      1.0, 1e-8);
}

TOXAL_TEST(thermo_optic_exact_zero_absorption_has_zero_relative_change) {
    auto problem = thermo_optic_problem(plate(0.0, 100.0));
    problem.max_iterations = 1;
    const auto result = solve_thermo_optic_3d(problem, accurate_optical_options());
    TOXAL_REQUIRE(result.converged);
    TOXAL_REQUIRE(result.history.size() == 1);
    TOXAL_REQUIRE(result.photothermal.total_absorbed_power_watts == 0.0);
    TOXAL_REQUIRE(result.history.front().relative_absorbed_power_change == 0.0);
}
