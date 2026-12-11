#include "test_framework.hpp"
#include "toxal/fem/adaptive_heat_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/fem/transient_heat_3d.hpp"
#include "../src/fem/transient_heat_3d_internal.hpp"
#include "../src/fem/positive_affine_source_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string_view>

namespace {
using namespace toxal::fem;

TransientHeat3DProblem unit_heat() {
    TransientHeat3DProblem problem;
    auto& p = problem.diffusion;
    p.mesh = {{{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}}, {{0,1,2,3}}};
    p.cell_diffusivity = {1.0};
    p.source = [](double, double, double) { return 0.0; };
    problem.cell_volumetric_capacity = {1.0};
    problem.initial_temperature = {0.0, 0.0, 0.0, 0.0};
    return problem;
}

TransientHeat3DProblem skewed_one_free_node_heat() {
    auto problem = unit_heat();
    problem.diffusion.mesh = {
        {{0.0,0.0,0.0}, {2.0,0.0,0.0},
         {0.0,1.0,0.0}, {0.5,0.25,2.0}},
        {{0U,1U,2U,3U}}
    };
    problem.diffusion.dirichlet_constraints = {
        {0U,0.0}, {1U,0.0}, {2U,0.0}
    };
    problem.initial_temperature = {0.0,0.0,0.0,10.0};
    return problem;
}

template<class F>
bool rejects(F&& fn) {
    try {
        fn();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
} // namespace

TOXAL_TEST(transient_heat_3d_insulated_uniform_source_ramps_exactly) {
    auto p = unit_heat();
    p.cell_volumetric_capacity = {4.0};
    p.diffusion.source = [](double, double, double) { return 8.0; };
    p.initial_temperature = {300,300,300,300};
    TransientHeat3DOptions options;
    options.time_step = 0.125;
    options.steps = 10;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                               TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        TOXAL_REQUIRE(result.linear_solvers.size() == options.steps);
        TOXAL_REQUIRE(result.diagnostics.size() == options.steps);
        TOXAL_REQUIRE_NEAR(result.final_time, 1.25, 1e-14);
        for (double temp : result.temperature) {
            TOXAL_REQUIRE_NEAR(temp, 302.5, 2e-9);
        }
        for (const auto& diag : result.diagnostics) {
            TOXAL_REQUIRE_NEAR(diag.source_energy, 1.0 / 6.0, 1e-13);
            TOXAL_REQUIRE_NEAR(diag.neumann_energy, 0.0, 1e-14);
            TOXAL_REQUIRE_NEAR(diag.dirichlet_energy, 0.0, 1e-14);
            TOXAL_REQUIRE_NEAR(diag.balance_residual, 0.0, 1e-10);
        }
    }
}


TOXAL_TEST(transient_heat_3d_time_dependent_uniform_source_uses_scheme_quadrature) {
    auto p = unit_heat();
    p.diffusion.source = {};
    p.diffusion.cell_source.clear();
    p.cell_volumetric_capacity = {2.0};
    p.initial_temperature = {300.0, 300.0, 300.0, 300.0};
    std::size_t samples = 0U;
    p.time_dependent_source = [&](double, double, double, double time) {
        ++samples;
        return time;
    };

    TransientHeat3DOptions options;
    options.start_time = 2.0;
    options.time_step = 0.1;
    options.steps = 10U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        samples = 0U;
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        const bool backward_euler = scheme == TransientHeat3DScheme::BackwardEuler;
        const double expected_rise = backward_euler ? 1.275 : 1.25;
        const double expected_source_energy = backward_euler ? 17.0 / 40.0 : 5.0 / 12.0;
        TOXAL_REQUIRE_NEAR(result.final_time, 3.0, 1e-14);
        for (const double temperature : result.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 300.0 + expected_rise, 2e-10);
        }
        double total_source_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            total_source_energy += diagnostic.source_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 1e-10);
        }
        TOXAL_REQUIRE_NEAR(total_source_energy, expected_source_energy, 1e-12);
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          100.0 + expected_source_energy, 2e-10);
        TOXAL_REQUIRE(samples == (backward_euler ? 40U : 44U));
    }
}

TOXAL_TEST(transient_heat_3d_dirichlet_decay_matches_closed_form_time_step) {
    auto p = unit_heat();
    p.initial_temperature = {0,0,0,10};
    p.diffusion.dirichlet_constraints = {{0,0}, {1,0}, {2,0}};
    TransientHeat3DOptions options;
    options.time_step = 0.1;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                               TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        // For a unit tetra: M_33=V/10=1/60, K_33=V=1/6.
        // BE: 10*(M_33)/(M_33+dt*K_33) = 5.
        // CN: 10*(M_33-dt*K_33/2)/(M_33+dt*K_33/2) = 10/3.
        TOXAL_REQUIRE_NEAR(result.temperature[3],
            scheme == TransientHeat3DScheme::BackwardEuler ? 5.0 : 10.0 / 3.0,
            2e-12);
        for (std::size_t i = 0; i < 3; ++i) {
            TOXAL_REQUIRE_NEAR(result.temperature[i], 0.0, 1e-15);
        }
        const auto& d = result.diagnostics[0];
        TOXAL_REQUIRE(d.dirichlet_energy < 0.0);
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 2e-12);
    }
}

TOXAL_TEST(transient_heat_3d_neumann_and_robin_satisfy_discrete_energy_budget) {
    auto p = unit_heat();
    p.initial_temperature = {300,300,300,300};
    p.diffusion.neumann_faces.push_back({
        {0,1,2}, [](double, double, double) { return 2.0; }
    });
    TransientHeat3DOptions options;
    options.time_step = 0.1;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    const auto neumann = solve_transient_heat_3d(p, options);
    TOXAL_REQUIRE_NEAR(neumann.diagnostics[0].neumann_energy, -0.1, 1e-13);
    TOXAL_REQUIRE_NEAR(neumann.diagnostics[0].heat_content, 50.0 - 0.1, 1e-10);
    TOXAL_REQUIRE_NEAR(neumann.diagnostics[0].balance_residual, 0.0, 1e-10);

    p.diffusion.neumann_faces.clear();
    p.diffusion.robin_faces.push_back({
        {0,1,2},
        [](double, double, double) { return 3.0; },
        [](double, double, double) { return 290.0; }
    });
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    const auto robin = solve_transient_heat_3d(p, options);
    TOXAL_REQUIRE(robin.diagnostics[0].robin_energy < 0.0);
    TOXAL_REQUIRE(robin.diagnostics[0].heat_content < 50.0);
    TOXAL_REQUIRE_NEAR(robin.diagnostics[0].balance_residual, 0.0, 1e-10);
}

TOXAL_TEST(transient_heat_3d_multicell_anisotropic_source_conserves_heat) {
    auto p = unit_heat();
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    p.diffusion.mesh = box.mesh;
    p.diffusion.cell_diffusivity.clear();
    p.diffusion.diffusivity_tensor = [](double, double, double) {
        return SymmetricTensor3D{4,3,2,0.3,0.1,-0.2};
    };
    p.diffusion.source = [](double, double, double) { return 1.0; };
    p.diffusion.cell_source.assign(box.mesh.elements.size(), 2.0);
    p.cell_volumetric_capacity.clear();
    p.volumetric_capacity = [](double x, double, double) { return 2.0 + x; };
    p.initial_temperature.assign(box.mesh.nodes.size(), 0.0);
    TransientHeat3DOptions options;
    options.time_step = 0.2;
    options.steps = 3;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    const auto result = solve_transient_heat_3d(p, options);
    TOXAL_REQUIRE(result.temperature.size() == box.mesh.nodes.size());
    for (const auto& d : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.source_energy, 0.6, 1e-12);
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-9);
    }
    TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content, 1.8, 1e-9);
}

TOXAL_TEST(transient_heat_3d_rejects_invalid_heat_capacity_bcs_and_time) {
    auto p = unit_heat();
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.cell_volumetric_capacity = {0.0};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.volumetric_capacity = [](double, double, double) { return 1.0; };
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.cell_volumetric_capacity.clear();
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.cell_volumetric_capacity = {1.0, 1.0};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.initial_temperature[0] = std::numeric_limits<double>::quiet_NaN();
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p; bad.diffusion.cell_source = {std::numeric_limits<double>::infinity()};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.time_dependent_source = [](double, double, double, double) {
            return std::numeric_limits<double>::quiet_NaN();
        };
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.dirichlet_faces = {{{0,1,2}, [](double, double, double) { return 0.0; }}};
        bad.diffusion.neumann_faces = {{{0,1,2}, [](double, double, double) { return 1.0; }}};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.robin_faces = {{{0,1,2},
            [](double, double, double) { return -1.0; },
            [](double, double, double) { return 300.0; }}};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.dirichlet_constraints = {{0,0},{0,1}};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto options = TransientHeat3DOptions{};
        options.time_step = -0.1;
        (void)solve_transient_heat_3d(p, options);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto options = TransientHeat3DOptions{};
        options.steps = 0;
        (void)solve_transient_heat_3d(p, options);
    }));
}


TOXAL_TEST(transient_heat_3d_cellwise_tensor_capacity_source_patch) {
    const auto box = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 1, 1, 1);
    auto p = unit_heat();
    p.diffusion.mesh = box.mesh;
    p.diffusion.cell_diffusivity.clear();
    p.diffusion.source = {};
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_source.clear();
    for (std::size_t i = 0; i < box.mesh.elements.size(); ++i) {
        const double capacity = 2.0 + static_cast<double>(i);
        p.cell_volumetric_capacity.push_back(capacity);
        p.diffusion.cell_source.push_back(4.0 * capacity);
        p.diffusion.cell_diffusivity_tensors.push_back({
            1.0 + static_cast<double>(i), 2.0 + static_cast<double>(i),
            3.0 + static_cast<double>(i), 0.1, 0.0, 0.05
        });
    }
    p.initial_temperature.assign(box.mesh.nodes.size(), 300.0);
    TransientHeat3DOptions options;
    options.time_step = 0.25;
    options.solver_options.relative_tolerance = 1e-12;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                               TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto solved = solve_transient_heat_3d(p, options);
        for (const double temperature : solved.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 301.0, 2e-9);
        }
        TOXAL_REQUIRE_NEAR(solved.diagnostics[0].source_energy, 4.5, 2e-11);
        TOXAL_REQUIRE_NEAR(solved.diagnostics[0].heat_content, 1354.5, 2e-8);
        TOXAL_REQUIRE_NEAR(solved.diagnostics[0].balance_residual, 0.0, 1e-8);
    }
}

TOXAL_TEST(transient_heat_3d_missing_spatial_and_cell_sources_means_zero_generation) {
    auto p = unit_heat();
    p.diffusion.source = {};
    p.diffusion.cell_source.clear();
    p.initial_temperature = {291.0, 291.0, 291.0, 291.0};
    TransientHeat3DOptions options;
    options.steps = 3;
    for (auto scheme : {TransientHeat3DScheme::BackwardEuler,
                        TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        for (double value : result.temperature) {
            TOXAL_REQUIRE_NEAR(value, 291.0, 1e-11);
        }
        for (const auto& budget : result.diagnostics) {
            TOXAL_REQUIRE_NEAR(budget.source_energy, 0.0, 1e-15);
            TOXAL_REQUIRE_NEAR(budget.balance_residual, 0.0, 1e-10);
        }
    }
}

TOXAL_TEST(transient_heat_3d_integrated_cell_tensors_preserve_source_energy) {
    auto p = unit_heat();
    const auto box = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 1, 1, 1);
    p.diffusion.mesh = box.mesh;
    p.diffusion.cell_diffusivity.clear();
    p.diffusion.cell_diffusivity_tensors.assign(box.mesh.elements.size(),
        SymmetricTensor3D{3.0, 2.0, 1.0, 0.2, 0.1, 0.0});
    for (std::size_t i = 1; i < p.diffusion.cell_diffusivity_tensors.size(); i += 2) {
        p.diffusion.cell_diffusivity_tensors[i] =
            SymmetricTensor3D{4.0, 2.0, 1.5, -0.2, 0.0, 0.1};
    }
    p.diffusion.source = [](double, double, double) { return 8.0; };
    p.cell_volumetric_capacity.assign(box.mesh.elements.size(), 4.0);
    p.initial_temperature.assign(box.mesh.nodes.size(), 300.0);
    TransientHeat3DOptions options;
    options.time_step = 0.25;
    options.steps = 6;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.solver_options.relative_tolerance = 1e-12;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    const auto result = solve_transient_heat_3d(p, options);
    TOXAL_REQUIRE(result.diagnostics.size() == 6U);
    for (double temperature : result.temperature) {
        TOXAL_REQUIRE_NEAR(temperature, 303.0, 2e-8);
    }
    for (const auto& d : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.source_energy, 2.0, 1e-10);
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-8);
    }
    TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content, 1212.0, 2e-7);
}

TOXAL_TEST(transient_heat_3d_integrated_cell_tensors_validate_input) {
    auto p = unit_heat();
    p.diffusion.cell_diffusivity.clear();
    p.diffusion.cell_diffusivity_tensors = {
        SymmetricTensor3D{2.0, 3.0, 4.0, 0.0, 0.0, 0.0}
    };
    const auto valid = solve_transient_heat_3d(p);
    TOXAL_REQUIRE(valid.temperature.size() == 4U);
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.cell_diffusivity_tensors[0].xx = -1.0;
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.cell_diffusivity_tensors.push_back(
            SymmetricTensor3D{2.0, 3.0, 4.0, 0.0, 0.0, 0.0});
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = p;
        bad.diffusion.cell_diffusivity = {1.0};
        (void)solve_transient_heat_3d(bad);
    }));
}

TOXAL_TEST(transient_heat_3d_temporal_convergence_matches_exact_decay) {
    // A single unit tetrahedron with only vertex 3 free has
    // M_33 = 1/60 and K_33 = 1/6, hence dT_3/dt = -10 T_3.
    // The exact final temperature at t=0.2 with T_3(0)=10 is
    // 10*exp(-2). Halving dt should reduce BE error by ~2 and
    // CN error by ~4. This separately verifies temporal order,
    // not just one-step algebra or global heat conservation.
    const double exact = 10.0 * std::exp(-2.0);
    const auto temporal_error = [&](TransientHeat3DScheme scheme,
                                    double dt, std::size_t steps) {
        auto p = unit_heat();
        p.initial_temperature = {0.0, 0.0, 0.0, 10.0};
        p.diffusion.dirichlet_constraints = {{0,0}, {1,0}, {2,0}};
        TransientHeat3DOptions options;
        options.scheme = scheme;
        options.start_time = 3.0;
        options.time_step = dt;
        options.steps = steps;
        options.solver_options.relative_tolerance = 1e-13;
        options.solver_options.preconditioner =
            toxal::linalg::PreconditionerType::Jacobi;
        const auto result = solve_transient_heat_3d(p, options);
        TOXAL_REQUIRE_NEAR(result.final_time, 3.2, 1e-14);
        TOXAL_REQUIRE(result.diagnostics.size() == steps);
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().time, 3.2, 1e-14);
        for (const auto& d : result.diagnostics) {
            TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-11);
        }
        return std::abs(result.temperature[3] - exact);
    };

    const double be_coarse = temporal_error(
        TransientHeat3DScheme::BackwardEuler, 0.05, 4);
    const double be_fine = temporal_error(
        TransientHeat3DScheme::BackwardEuler, 0.025, 8);
    TOXAL_REQUIRE(be_fine > 0.0);
    TOXAL_REQUIRE(be_coarse / be_fine > 1.75);
    TOXAL_REQUIRE(be_coarse / be_fine < 2.2);

    const double cn_coarse = temporal_error(
        TransientHeat3DScheme::CrankNicolson, 0.05, 4);
    const double cn_fine = temporal_error(
        TransientHeat3DScheme::CrankNicolson, 0.025, 8);
    TOXAL_REQUIRE(cn_fine > 0.0);
    TOXAL_REQUIRE(cn_coarse / cn_fine > 3.5);
    TOXAL_REQUIRE(cn_coarse / cn_fine < 4.5);
    TOXAL_REQUIRE(cn_fine < be_fine);
}


TOXAL_TEST(transient_heat_3d_time_dependent_dirichlet_node_and_face_track_physical_time) {
    auto p = unit_heat();
    p.time_dependent_dirichlet_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double time) { return 2.0 * time; }
    });
    p.time_dependent_dirichlet_constraints.push_back({
        3U, [](double, double, double, double time) { return 2.0 * time; }
    });

    TransientHeat3DOptions options;
    options.start_time = 2.0;
    options.time_step = 0.1;
    options.steps = 5U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        TOXAL_REQUIRE_NEAR(result.final_time, 2.5, 1e-14);
        for (const double temperature : result.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 5.0, 1e-12);
        }
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          5.0 / 6.0, 1e-11);
        double imposed_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            imposed_energy += diagnostic.dirichlet_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-10);
        }
        TOXAL_REQUIRE_NEAR(imposed_energy, 1.0 / 6.0, 2e-10);
    }
}

TOXAL_TEST(transient_heat_3d_time_dependent_neumann_uses_scheme_time_quadrature) {
    auto p = unit_heat();
    p.time_dependent_neumann_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double time) { return time; }
    });

    TransientHeat3DOptions options;
    options.start_time = 0.0;
    options.time_step = 0.1;
    options.steps = 10U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_transient_heat_3d(p, options);
        const double expected_energy =
            scheme == TransientHeat3DScheme::BackwardEuler ? -0.275 : -0.25;
        double total_neumann_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            total_neumann_energy += diagnostic.neumann_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-10);
        }
        TOXAL_REQUIRE_NEAR(total_neumann_energy, expected_energy, 2e-12);
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          expected_energy, 2e-10);
    }
}

TOXAL_TEST(transient_heat_3d_time_dependent_robin_uses_endpoint_operators_and_energy) {
    auto p = unit_heat();
    p.initial_temperature = {0.0, 0.0, 0.0, 10.0};
    p.diffusion.dirichlet_constraints = {{0U, 0.0}, {1U, 0.0}, {2U, 0.0}};
    p.time_dependent_robin_faces.push_back({
        {0U, 1U, 3U},
        [](double, double, double, double time) { return 2.0 + time; },
        [](double, double, double, double time) { return 3.0 + 2.0 * time; }
    });

    TransientHeat3DOptions options;
    options.start_time = 0.2;
    options.time_step = 0.1;
    options.steps = 5U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    constexpr double mass = 1.0 / 60.0;
    constexpr double conductivity = 1.0 / 6.0;
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const double theta =
            scheme == TransientHeat3DScheme::BackwardEuler ? 1.0 : 0.5;
        double expected_temperature = 10.0;
        const auto result = solve_transient_heat_3d(p, options);
        TOXAL_REQUIRE(result.diagnostics.size() == options.steps);

        for (std::size_t step = 1U; step <= options.steps; ++step) {
            const double previous_temperature = expected_temperature;
            const double previous_time = options.start_time +
                options.time_step * static_cast<double>(step - 1U);
            const double next_time = options.start_time +
                options.time_step * static_cast<double>(step);
            const double previous_transfer = 2.0 + previous_time;
            const double next_transfer = 2.0 + next_time;
            const double previous_ambient = 3.0 + 2.0 * previous_time;
            const double next_ambient = 3.0 + 2.0 * next_time;
            const double previous_load =
                previous_transfer * previous_ambient / 6.0;
            const double next_load =
                next_transfer * next_ambient / 6.0;
            const double previous_robin = previous_transfer / 12.0;
            const double next_robin = next_transfer / 12.0;

            if (theta == 1.0) {
                expected_temperature =
                    (mass * previous_temperature +
                     options.time_step * next_load) /
                    (mass + options.time_step * (conductivity + next_robin));
            } else {
                expected_temperature =
                    ((mass - 0.5 * options.time_step *
                         (conductivity + previous_robin)) *
                         previous_temperature +
                     0.5 * options.time_step * (previous_load + next_load)) /
                    (mass + 0.5 * options.time_step *
                        (conductivity + next_robin));
            }

            const double expected_robin_energy = options.time_step * (
                theta * (next_transfer * next_ambient / 2.0 -
                         next_transfer * expected_temperature / 6.0) +
                (1.0 - theta) *
                    (previous_transfer * previous_ambient / 2.0 -
                     previous_transfer * previous_temperature / 6.0));
            const auto& diagnostic = result.diagnostics[step - 1U];
            TOXAL_REQUIRE_NEAR(diagnostic.time, next_time, 1e-14);
            TOXAL_REQUIRE_NEAR(
                diagnostic.robin_energy, expected_robin_energy, 2e-12);
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-10);
        }
        TOXAL_REQUIRE_NEAR(result.temperature[3], expected_temperature, 2e-11);
        for (std::size_t node = 0U; node < 3U; ++node) {
            TOXAL_REQUIRE_NEAR(result.temperature[node], 0.0, 1e-15);
        }
    }
}

TOXAL_TEST(adaptive_heat_3d_accepts_time_dependent_robin_boundaries) {
    auto p = unit_heat();
    p.initial_temperature = {300.0, 300.0, 300.0, 300.0};
    p.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double time) { return 2.0 + time; },
        [](double, double, double, double time) { return 290.0 + time; }
    });

    AdaptiveHeat3DOptions options;
    options.start_time = 1.0;
    options.end_time = 1.2;
    options.initial_step = 0.1;
    options.min_step = 0.1;
    options.max_step = 0.1;
    options.absolute_tolerance = 1000.0;
    options.relative_tolerance = 0.0;
    options.max_attempts = 10U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_adaptive_heat_3d(p, options);
        TOXAL_REQUIRE_NEAR(result.final_time, options.end_time, 1e-14);
        TOXAL_REQUIRE(result.accepted_steps == 2U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        TOXAL_REQUIRE(result.diagnostics.size() == result.accepted_steps);
        TOXAL_REQUIRE(result.full_step_operator_builds > 1U);
        TOXAL_REQUIRE(result.half_step_operator_builds > 1U);
        TOXAL_REQUIRE(result.full_step_ic0_factor_builds > 1U);
        TOXAL_REQUIRE(result.half_step_ic0_factor_builds > 1U);

        TransientHeat3DOptions fixed;
        fixed.scheme = scheme;
        fixed.start_time = options.start_time;
        fixed.time_step = 0.05;
        fixed.steps = 4U;
        fixed.solver_options = options.solver_options;
        const auto reference = solve_transient_heat_3d(p, fixed);

        double adaptive_robin_energy = 0.0;
        double fixed_robin_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            adaptive_robin_energy += diagnostic.robin_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-8);
        }
        for (const auto& diagnostic : reference.diagnostics) {
            fixed_robin_energy += diagnostic.robin_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-8);
        }
        TOXAL_REQUIRE_NEAR(adaptive_robin_energy, fixed_robin_energy, 2e-10);
        for (std::size_t node = 0U; node < result.temperature.size(); ++node) {
            TOXAL_REQUIRE_NEAR(result.temperature[node], reference.temperature[node],
                              2e-10);
        }
    }
}

TOXAL_TEST(adaptive_heat_3d_reuses_robin_matrix_when_only_ambient_changes) {
    auto p = unit_heat();
    p.initial_temperature = {300.0, 300.0, 300.0, 300.0};
    p.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return 2.0; },
        [](double, double, double, double time) { return 290.0 + time; }
    });

    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.start_time = 1.0;
    options.end_time = 1.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 1000.0;
    options.relative_tolerance = 0.0;
    options.max_attempts = 10U;
    options.solver_options.relative_tolerance = 1e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto result = solve_adaptive_heat_3d(p, options);
    TOXAL_REQUIRE(result.accepted_steps == 4U);
    TOXAL_REQUIRE(result.rejected_steps == 0U);
    TOXAL_REQUIRE(result.full_step_operator_builds == 1U);
    TOXAL_REQUIRE(result.half_step_operator_builds == 1U);
    TOXAL_REQUIRE(result.full_step_ic0_factor_builds == 1U);
    TOXAL_REQUIRE(result.half_step_ic0_factor_builds == 1U);
    for (const auto& diagnostic : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2e-8);
    }
}

TOXAL_TEST(transient_heat_3d_rejects_invalid_time_dependent_boundary_data) {
    auto bad_dirichlet = unit_heat();
    bad_dirichlet.time_dependent_dirichlet_constraints.push_back({
        3U, [](double, double, double, double) {
            return std::numeric_limits<double>::quiet_NaN();
        }
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(bad_dirichlet);
    }));

    auto bad_neumann = unit_heat();
    bad_neumann.time_dependent_neumann_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) {
            return std::numeric_limits<double>::infinity();
        }
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(bad_neumann);
    }));

    auto missing_callback = unit_heat();
    missing_callback.time_dependent_dirichlet_faces.push_back({{0U, 1U, 2U}, {}});
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(missing_callback);
    }));

    auto bad_robin = unit_heat();
    bad_robin.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return -1.0; },
        [](double, double, double, double) { return 300.0; }
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(bad_robin);
    }));

    auto missing_robin_callback = unit_heat();
    missing_robin_callback.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return 1.0; },
        {}
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(missing_robin_callback);
    }));

    auto nonfinite_robin_ambient = unit_heat();
    nonfinite_robin_ambient.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return 1.0; },
        [](double, double, double, double) {
            return std::numeric_limits<double>::quiet_NaN();
        }
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(nonfinite_robin_ambient);
    }));

    auto overlapping_robin = unit_heat();
    overlapping_robin.time_dependent_neumann_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return 0.0; }
    });
    overlapping_robin.time_dependent_robin_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double) { return 1.0; },
        [](double, double, double, double) { return 300.0; }
    });
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_transient_heat_3d(overlapping_robin);
    }));
}


TOXAL_TEST(transient_heat_3d_time_dependent_natural_fluxes_are_exact_on_skewed_tetrahedron) {
    // The slanted tetrahedron has V=2/3. On face (0,1,3), A=sqrt(65)/4.
    // For the free vertex 3, grad(phi_3)=(0,0,1/2), so M_33=1/15
    // and K_33=1/6. Face integrals are int(phi_3)=A/3 and
    // int(phi_3^2)=A/6; these values are independent of TOXAL assembly.
    constexpr double volume = 2.0 / 3.0;
    constexpr double mass = 1.0 / 15.0;
    constexpr double conductivity = 1.0 / 6.0;
    const double area = std::sqrt(65.0) / 4.0;

    TransientHeat3DOptions options;
    options.start_time = 0.2;
    options.time_step = 0.05;
    options.steps = 4U;
    options.retain_step_solutions = true;
    options.solver_options.relative_tolerance = 1.0e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const double theta =
            scheme == TransientHeat3DScheme::BackwardEuler ? 1.0 : 0.5;

        auto robin_problem = skewed_one_free_node_heat();
        robin_problem.time_dependent_robin_faces.push_back({
            {0U,1U,3U},
            [](double, double, double, double time) { return 2.0 + time; },
            [](double, double, double, double time) { return 300.0 + 4.0 * time; }
        });
        const auto robin_result = solve_transient_heat_3d(robin_problem, options);
        double expected_robin_temperature = 10.0;
        for (std::size_t step = 0; step < options.steps; ++step) {
            const double t0 = options.start_time +
                options.time_step * static_cast<double>(step);
            const double t1 = t0 + options.time_step;
            const double h0 = 2.0 + t0;
            const double h1 = 2.0 + t1;
            const double ambient0 = 300.0 + 4.0 * t0;
            const double ambient1 = 300.0 + 4.0 * t1;
            const double r0 = h0 * area / 6.0;
            const double r1 = h1 * area / 6.0;
            const double b0 = h0 * ambient0 * area / 3.0;
            const double b1 = h1 * ambient1 * area / 3.0;
            const double previous_temperature = expected_robin_temperature;
            expected_robin_temperature = (
                (mass - (1.0 - theta) * options.time_step *
                    (conductivity + r0)) * previous_temperature +
                options.time_step * (
                    theta * b1 + (1.0 - theta) * b0
                )
            ) / (
                mass + theta * options.time_step * (conductivity + r1)
            );

            const double expected_heat = volume * expected_robin_temperature / 4.0;
            const double expected_robin_energy = options.time_step * (
                theta * h1 * area *
                    (ambient1 - expected_robin_temperature / 3.0) +
                (1.0 - theta) * h0 * area *
                    (ambient0 - previous_temperature / 3.0)
            );
            TOXAL_REQUIRE_NEAR(
                robin_result.linear_solvers[step].solution[3],
                expected_robin_temperature, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                robin_result.diagnostics[step].heat_content,
                expected_heat, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                robin_result.diagnostics[step].robin_energy,
                expected_robin_energy, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                robin_result.diagnostics[step].balance_residual,
                0.0, 3.0e-9);
        }
        TOXAL_REQUIRE_NEAR(
            robin_result.temperature[3], expected_robin_temperature, 3.0e-10);

        auto neumann_problem = skewed_one_free_node_heat();
        neumann_problem.time_dependent_neumann_faces.push_back({
            {0U,1U,3U},
            [](double, double, double, double time) { return 4.0 + 2.0 * time; }
        });
        const auto neumann_result =
            solve_transient_heat_3d(neumann_problem, options);
        double expected_neumann_temperature = 10.0;
        for (std::size_t step = 0; step < options.steps; ++step) {
            const double t0 = options.start_time +
                options.time_step * static_cast<double>(step);
            const double t1 = t0 + options.time_step;
            const double q0 = 4.0 + 2.0 * t0;
            const double q1 = 4.0 + 2.0 * t1;
            const double load0 = -q0 * area / 3.0;
            const double load1 = -q1 * area / 3.0;
            const double previous_temperature = expected_neumann_temperature;
            expected_neumann_temperature = (
                (mass - (1.0 - theta) * options.time_step * conductivity) *
                    previous_temperature +
                options.time_step * (
                    theta * load1 + (1.0 - theta) * load0
                )
            ) / (mass + theta * options.time_step * conductivity);

            const double expected_heat = volume * expected_neumann_temperature / 4.0;
            const double expected_neumann_energy = -options.time_step * area *
                (theta * q1 + (1.0 - theta) * q0);
            TOXAL_REQUIRE_NEAR(
                neumann_result.linear_solvers[step].solution[3],
                expected_neumann_temperature, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                neumann_result.diagnostics[step].heat_content,
                expected_heat, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                neumann_result.diagnostics[step].neumann_energy,
                expected_neumann_energy, 3.0e-10);
            TOXAL_REQUIRE_NEAR(
                neumann_result.diagnostics[step].balance_residual,
                0.0, 3.0e-9);
        }
        TOXAL_REQUIRE_NEAR(
            neumann_result.temperature[3], expected_neumann_temperature, 3.0e-10);
    }
}


TOXAL_TEST(transient_heat_3d_time_dependent_materials_preserve_energy_and_temporal_order) {
    const auto make_problem = []() {
        auto problem = unit_heat();
        problem.diffusion.cell_diffusivity.clear();
        problem.diffusion.cell_diffusivity_tensors.clear();
        problem.diffusion.diffusivity = {};
        problem.diffusion.diffusivity_tensor = {};
        problem.diffusion.source = {};
        problem.diffusion.cell_source.clear();
        problem.diffusion.dirichlet_constraints = {
            {0U,0.0}, {1U,0.0}, {2U,0.0}
        };
        problem.volumetric_capacity = {};
        problem.cell_volumetric_capacity.clear();
        problem.time_dependent_diffusivity =
            [](double, double, double, double time) { return 2.0 + time; };
        problem.time_dependent_volumetric_capacity =
            [](double, double, double, double time) { return 2.0 + time; };
        problem.initial_temperature = {0.0, 0.0, 0.0, 10.0};
        return problem;
    };
    const auto solve = [&](TransientHeat3DScheme scheme, double dt,
                           std::size_t steps, bool tensor_conductivity = false) {
        auto problem = make_problem();
        if (tensor_conductivity) {
            problem.time_dependent_diffusivity = {};
            problem.time_dependent_diffusivity_tensor =
                [](double, double, double, double time) {
                    const double k = 2.0 + time;
                    return SymmetricTensor3D{k, k, k, 0.0, 0.0, 0.0};
                };
        }
        TransientHeat3DOptions options;
        options.scheme = scheme;
        options.start_time = 0.3;
        options.time_step = dt;
        options.steps = steps;
        options.solver_options.relative_tolerance = 1.0e-13;
        options.solver_options.preconditioner =
            toxal::linalg::PreconditionerType::Jacobi;
        const auto result = solve_transient_heat_3d(problem, options);
        TOXAL_REQUIRE_NEAR(result.final_time, 0.5, 2.0e-14);
        for (const auto& diagnostic : result.diagnostics) {
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 3.0e-10);
        }
        TOXAL_REQUIRE_NEAR(
            result.diagnostics.back().heat_content,
            2.5 * result.temperature[3] / 24.0, 3.0e-10);
        return result;
    };

    // With C(t)=k(t)=2+t, the free-DOF equation reduces to
    // d(C*T)/dt = -10*(C*T). Thus T(0.5)=23*exp(-2)/2.5.
    const double exact = 23.0 * std::exp(-2.0) / 2.5;
    const auto be_coarse = solve(TransientHeat3DScheme::BackwardEuler, 0.1, 2U);
    const auto be_fine = solve(TransientHeat3DScheme::BackwardEuler, 0.05, 4U);
    const auto cn_coarse = solve(TransientHeat3DScheme::CrankNicolson, 0.1, 2U);
    const auto cn_fine = solve(TransientHeat3DScheme::CrankNicolson, 0.05, 4U);
    const double be_coarse_error = std::abs(be_coarse.temperature[3] - exact);
    const double be_fine_error = std::abs(be_fine.temperature[3] - exact);
    const double cn_coarse_error = std::abs(cn_coarse.temperature[3] - exact);
    const double cn_fine_error = std::abs(cn_fine.temperature[3] - exact);
    TOXAL_REQUIRE(be_fine_error > 0.0);
    TOXAL_REQUIRE(cn_fine_error > 0.0);
    TOXAL_REQUIRE(be_coarse_error / be_fine_error > 1.7);
    TOXAL_REQUIRE(be_coarse_error / be_fine_error < 2.2);
    TOXAL_REQUIRE(cn_coarse_error / cn_fine_error > 3.5);
    TOXAL_REQUIRE(cn_coarse_error / cn_fine_error < 4.5);
    TOXAL_REQUIRE(cn_fine_error < be_fine_error);

    const auto tensor = solve(
        TransientHeat3DScheme::CrankNicolson, 0.05, 4U, true);
    TOXAL_REQUIRE_NEAR(
        tensor.temperature[3], cn_fine.temperature[3], 2.0e-11);

    // Exercise each mixed static/dynamic material combination as well.
    auto dynamic_k_only = make_problem();
    dynamic_k_only.time_dependent_volumetric_capacity = {};
    dynamic_k_only.cell_volumetric_capacity = {1.0};
    TransientHeat3DOptions mixed_options;
    mixed_options.scheme = TransientHeat3DScheme::CrankNicolson;
    mixed_options.start_time = 0.3;
    mixed_options.time_step = 0.05;
    mixed_options.steps = 4U;
    mixed_options.solver_options.relative_tolerance = 1.0e-13;
    mixed_options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;
    const auto dynamic_k_result =
        solve_transient_heat_3d(dynamic_k_only, mixed_options);
    for (const auto& diagnostic : dynamic_k_result.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 3.0e-10);
    }

    auto dynamic_capacity_only = make_problem();
    dynamic_capacity_only.time_dependent_diffusivity = {};
    dynamic_capacity_only.diffusion.cell_diffusivity = {1.0};
    const auto dynamic_capacity_result =
        solve_transient_heat_3d(dynamic_capacity_only, mixed_options);
    for (const auto& diagnostic : dynamic_capacity_result.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 3.0e-10);
    }
}

TOXAL_TEST(transient_heat_3d_rejects_invalid_time_dependent_materials) {
    const auto make_problem = []() {
        auto problem = unit_heat();
        problem.diffusion.cell_diffusivity.clear();
        problem.diffusion.cell_diffusivity_tensors.clear();
        problem.diffusion.diffusivity = {};
        problem.diffusion.diffusivity_tensor = {};
        problem.diffusion.source = {};
        problem.diffusion.cell_source.clear();
        problem.volumetric_capacity = {};
        problem.cell_volumetric_capacity.clear();
        problem.time_dependent_diffusivity =
            [](double, double, double, double) { return 1.0; };
        problem.time_dependent_volumetric_capacity =
            [](double, double, double, double) { return 1.0; };
        return problem;
    };
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.time_dependent_volumetric_capacity =
            [](double, double, double, double) { return 0.0; };
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.time_dependent_diffusivity =
            [](double, double, double, double) { return -1.0; };
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.time_dependent_diffusivity = {};
        bad.time_dependent_diffusivity_tensor =
            [](double, double, double, double) {
                return SymmetricTensor3D{-1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
            };
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.diffusion.cell_diffusivity = {1.0};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.cell_volumetric_capacity = {1.0};
        (void)solve_transient_heat_3d(bad);
    }));
    TOXAL_REQUIRE(rejects([&] {
        auto bad = make_problem();
        bad.time_dependent_diffusivity_tensor =
            [](double, double, double, double) {
                return SymmetricTensor3D{1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
            };
        (void)solve_transient_heat_3d(bad);
    }));
}

TOXAL_TEST(transient_heat_3d_static_mass_is_exactly_symmetric) {
    for (const bool dynamic_conductivity : {false, true}) {
        for (const bool cell_capacity : {false, true}) {
            auto p = unit_heat();
            p.diffusion.mesh = make_box_mesh_3d(0, 1, 0, 0.5, 0, 0.25, 4, 2, 2).mesh;
            p.initial_temperature.assign(p.diffusion.mesh.nodes.size(), 300.0);
            p.diffusion.cell_diffusivity.clear();
            if (dynamic_conductivity) {
                p.time_dependent_diffusivity =
                    [](double x, double, double, double t) { return (1.0 + x) * (1.0 + t); };
            } else {
                p.diffusion.diffusivity =
                    [](double x, double, double) { return 1.0 + x; };
            }
            double expected = 4.5 * 0.125; // Integral of 4+x over the box.
            if (cell_capacity) {
                p.cell_volumetric_capacity.resize(p.diffusion.mesh.elements.size());
                expected = 0.0;
                const double volume = 0.125 /
                    static_cast<double>(p.diffusion.mesh.elements.size());
                for (std::size_t i = 0; i < p.cell_volumetric_capacity.size(); ++i) {
                    p.cell_volumetric_capacity[i] = 3.7 + 0.125 * static_cast<double>(i % 9U);
                    expected += volume * p.cell_volumetric_capacity[i];
                }
            } else {
                p.cell_volumetric_capacity.clear();
                p.volumetric_capacity =
                    [](double x, double, double) { return 4.0 + x; };
            }
            const auto prepared = toxal::fem::detail::prepare_transient_heat_3d(p, 0.25);
            const auto& mass = *prepared.mass;
            std::size_t off_diagonal = 0;
            double total = 0.0;
            mass.for_each_nonzero([&](std::size_t i, std::size_t j, double value) {
                TOXAL_REQUIRE(value > 0.0);
                if (i != j) ++off_diagonal;
                TOXAL_REQUIRE(value == mass.at(j, i));
                total += value;
            });
            TOXAL_REQUIRE(off_diagonal > 0);
            TOXAL_REQUIRE_NEAR(total, expected, 2e-14);
        }
    }
}

TOXAL_TEST(transient_heat_3d_static_duplicate_overflow_waits_for_late_inputs) {
    using namespace toxal::fem;
    const auto check = [](bool varying_conductivity) {
        TransientHeat3DProblem p;
        // Two tetrahedra meet at the origin. Their individual mass diagonals
        // there are finite (~1.07e308 each), but their sum overflows binary64.
        // A third, separate cell supplies the later invalid source callback.
        p.diffusion.mesh = {
            {{0,0,0}, {4,0,0}, {0,4,0}, {0,0,4},
             {-4,0,0}, {0,-4,0}, {0,0,-4},
             {10,0,0}, {11,0,0}, {10,1,0}, {10,0,1}},
            {{0,1,2,3}, {0,4,5,6}, {7,8,9,10}}
        };
        p.initial_temperature.assign(p.diffusion.mesh.nodes.size(),0.0);
        p.cell_volumetric_capacity = {1e308,1e308,1.0};
        if (varying_conductivity) {
            p.time_dependent_diffusivity = [](double,double,double,double) { return 1.0; };
        } else {
            p.diffusion.cell_diffusivity = {1.0,1.0,1.0};
        }
        bool saw_overflow = false;
        try {
            (void)detail::prepare_transient_heat_3d(p,0.0);
        } catch (const std::overflow_error& error) {
            saw_overflow = std::string_view(error.what()) ==
                "CSR duplicate accumulation produced a non-finite value.";
        }
        TOXAL_REQUIRE(saw_overflow);

        std::size_t samples=0;
        p.diffusion.source = [&](double,double,double) {
            return ++samples == 12U ? std::numeric_limits<double>::quiet_NaN() : 0.0;
        };
        bool saw_source_error = false;
        try {
            (void)detail::prepare_transient_heat_3d(p,0.0);
        } catch (const std::invalid_argument& error) {
            saw_source_error = std::string_view(error.what()) ==
                "Transient 3D source must be finite.";
        }
        TOXAL_REQUIRE(saw_source_error);
        TOXAL_REQUIRE(samples==12U);
    };
    check(false);
    check(true);
}

TOXAL_TEST(transient_heat_3d_endpoint_snapshot_distinguishes_absent_equal_and_changed) {
    using namespace toxal::fem::detail;
    using toxal::linalg::CsrMatrix;
    auto a=CsrMatrix::from_triplets(2,2,{{0,0,1.0},{1,1,2.0}});
    const auto equal_a=a;
    const auto changed=CsrMatrix::from_triplets(2,2,{{0,0,1.0},{1,1,2.0000000000000004}});
    const auto zero=CsrMatrix::from_triplets(2,2,{});
    CsrEndpointSnapshot cache;
    TOXAL_REQUIRE(cache.matches(nullptr,nullptr));
    TOXAL_REQUIRE(!cache.matches(&zero,nullptr));
    cache.remember(&a,&equal_a);
    TOXAL_REQUIRE(cache.stored_matrices()==1U);
    TOXAL_REQUIRE(cache.matches(&equal_a,&a));
    a=changed;
    TOXAL_REQUIRE(!cache.matches(&a,&a));
    TOXAL_REQUIRE(cache.matches(&equal_a,&equal_a));
    cache.remember(&a,&equal_a);
    TOXAL_REQUIRE(cache.stored_matrices()==2U);
    TOXAL_REQUIRE(cache.matches(&changed,&equal_a));
    TOXAL_REQUIRE(!cache.matches(&equal_a,&a));
    cache.remember(nullptr,&zero);
    TOXAL_REQUIRE(cache.stored_matrices()==1U);
    TOXAL_REQUIRE(cache.matches(nullptr,&zero));
    TOXAL_REQUIRE(!cache.matches(&zero,nullptr));
    TOXAL_REQUIRE(!cache.matches(nullptr,nullptr));
    cache.remember(&zero,nullptr);
    TOXAL_REQUIRE(cache.matches(&zero,nullptr));
    TOXAL_REQUIRE(!cache.matches(nullptr,&zero));
    cache.remember(nullptr,nullptr);
    TOXAL_REQUIRE(cache.stored_matrices()==0U);
    TOXAL_REQUIRE(cache.matches(nullptr,nullptr));
}

TOXAL_TEST(transient_heat_3d_failed_rebuild_leaves_no_operator_and_can_recover) {
    using namespace toxal::fem;
    auto p=unit_heat();
    p.diffusion.cell_diffusivity={24.0};
    p.initial_temperature={0.0,0.0,0.0,0.0};
    const auto prepared=detail::prepare_transient_heat_3d(p,0.0);
    detail::TransientHeat3DStepCache cache;
    TransientHeat3DOptions good;
    good.steps=1;
    good.time_step=0.125;
    const auto baseline=detail::solve_prepared_transient_heat_3d(prepared,good,p.initial_temperature,cache);
    TOXAL_REQUIRE(cache.operator_builds==1U && cache.operators.has_value());
    TOXAL_REQUIRE(cache.material_mass.stored_matrices()==1U);
    TOXAL_REQUIRE(cache.material_stiffness.stored_matrices()==1U);
    auto bad=good;
    bad.time_step=std::numeric_limits<double>::max();
    std::size_t observed_frames=0;
    bad.on_step=[&](std::size_t, double, const auto&) { ++observed_frames; };
    bool failed=false;
    try {
        (void)detail::solve_prepared_transient_heat_3d(prepared,bad,p.initial_temperature,cache);
    } catch(const std::overflow_error& e) {
        failed=std::string_view(e.what())=="CSR linear combination produced a non-finite value.";
    }
    TOXAL_REQUIRE(failed && observed_frames==1U);
    TOXAL_REQUIRE(cache.operator_builds==1U && !cache.operators.has_value());
    const auto recovered=detail::solve_prepared_transient_heat_3d(prepared,good,p.initial_temperature,cache);
    TOXAL_REQUIRE(cache.operator_builds==2U && cache.operators.has_value());
    TOXAL_REQUIRE(recovered.temperature==baseline.temperature);
}

TOXAL_TEST(transient_heat_3d_endpoint_snapshot_shares_only_the_correct_sealed_owner) {
    using namespace toxal::fem::detail;
    using toxal::linalg::CsrMatrix;
    const auto a=CsrMatrix::from_triplets(2,2,{{0,0,1.0},{1,1,2.0}});
    const auto b=CsrMatrix::from_triplets(2,2,{{0,0,1.0},{1,1,3.0}});
    auto first=std::make_shared<const CsrMatrix>(a);
    auto second=std::make_shared<const CsrMatrix>(b);
    std::weak_ptr<const CsrMatrix> first_life=first;
    std::weak_ptr<const CsrMatrix> second_life=second;
    CsrEndpointSnapshot cache;
    cache.remember({first.get(),first},{second.get(),second});
    TOXAL_REQUIRE(cache.next_matrix()==second.get());
    TOXAL_REQUIRE(cache.matches(&a,&b) && cache.stored_matrices()==2U);
    bool rejected=false;
    try {
        cache.remember({first.get(),second},{nullptr,{}});
    } catch (const std::invalid_argument&) {
        rejected=true;
    }
    TOXAL_REQUIRE(rejected && cache.matches(&a,&b));
    first.reset();
    second.reset();
    TOXAL_REQUIRE(!first_life.expired() && !second_life.expired());
    TOXAL_REQUIRE(cache.matches(&a,&b) && !cache.matches(&b,&a));

    {
        const auto owner=second_life.lock();
        const auto equivalent=std::make_shared<const CsrMatrix>(b);
        cache.remember({owner.get(),owner},{equivalent.get(),equivalent});
        TOXAL_REQUIRE(cache.next_matrix()==owner.get() && cache.stored_matrices()==1U);
        TOXAL_REQUIRE(cache.matches(equivalent.get(),equivalent.get()));
    }
    TOXAL_REQUIRE(first_life.expired() && !second_life.expired());
    cache.remember(nullptr,nullptr);
    TOXAL_REQUIRE(second_life.expired() && cache.matches(nullptr,nullptr));
}

TOXAL_TEST(transient_heat_3d_retires_only_known_stale_slots_before_endpoint_assembly) {
    using namespace toxal::fem;
    for (bool changing : {false,true}) {
        auto p=unit_heat();
        p.cell_volumetric_capacity.clear();
        detail::TransientHeat3DStepCache cache;
        std::vector<double> evaluated_times;
        p.time_dependent_volumetric_capacity=[&](double,double,double,double t) {
            evaluated_times.push_back(t);
            if (t==0.25) {
                TOXAL_REQUIRE(cache.operators.has_value()!=changing);
                TOXAL_REQUIRE(cache.material_mass.stored_matrices()==(changing ? 0U : 1U));
                TOXAL_REQUIRE(cache.operator_builds==1U);
                TOXAL_REQUIRE(cache.cached_cg.factor_builds()==1U);
            }
            return changing ? 2.0+t : 2.0;
        };
        const auto prepared=detail::prepare_transient_heat_3d(p,0.0);
        TransientHeat3DOptions opts;
        opts.steps=2;
        opts.time_step=0.125;
        opts.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
        const auto solved=detail::solve_prepared_transient_heat_3d(prepared,opts,p.initial_temperature,cache);
        TOXAL_REQUIRE(evaluated_times==std::vector<double>(
            {0,0,0,0,0.125,0.125,0.125,0.125,0.25,0.25,0.25,0.25}));
        TOXAL_REQUIRE(cache.operator_builds==(changing ? 2U : 1U));
        TOXAL_REQUIRE(cache.cached_cg.factor_builds()==(changing ? 2U : 1U));
        TOXAL_REQUIRE(solved.temperature==p.initial_temperature);
    }
}

TOXAL_TEST(transient_heat_3d_cache_shares_sealed_static_material_owners) {
    using namespace toxal::fem;
    auto p=unit_heat();
    detail::TransientHeat3DStepCache first, second;
    std::weak_ptr<const toxal::linalg::CsrMatrix> mass, stiffness;
    {
        const auto prepared=detail::prepare_transient_heat_3d(p,0.0);
        mass=prepared.mass;
        stiffness=prepared.stiffness;
        TransientHeat3DOptions opts;
        opts.steps=2;
        opts.time_step=0.125;
        for (auto* cache : {&first,&second}) {
            const auto result=detail::solve_prepared_transient_heat_3d(
                prepared,opts,p.initial_temperature,*cache);
            TOXAL_REQUIRE(result.temperature==p.initial_temperature);
            TOXAL_REQUIRE(cache->operator_builds==1U);
            TOXAL_REQUIRE(cache->material_mass.next_matrix()==prepared.mass.get());
            TOXAL_REQUIRE(cache->material_stiffness.next_matrix()==prepared.stiffness.get());
            TOXAL_REQUIRE(cache->material_mass.stored_matrices()==1U);
            TOXAL_REQUIRE(cache->material_stiffness.stored_matrices()==1U);
        }
    }
    TOXAL_REQUIRE(!mass.expired() && !stiffness.expired());
    first.discard_operator_slot();
    TOXAL_REQUIRE(!mass.expired() && !stiffness.expired());
    second.discard_operator_slot();
    TOXAL_REQUIRE(mass.expired() && stiffness.expired());

    p.diffusion.cell_diffusivity.clear();
    p.time_dependent_diffusivity=[](double,double,double,double){return 1.0;};
    const auto dynamic_prepared=detail::prepare_transient_heat_3d(p,0.0);
    TOXAL_REQUIRE(dynamic_prepared.stiffness==dynamic_prepared.robin);
}

TOXAL_TEST(transient_heat_3d_exact_jacobian_cache_handles_runs_and_dense_fallback) {
    using toxal::fem::detail::ElementJacobianSequence;
    const auto nearby=std::nextafter(1.0,2.0);
    const auto check=[](const auto& values,bool dense,std::size_t runs) {
        ElementJacobianSequence storage(values.size());
        for (double v:values) storage.append(v);
        TOXAL_REQUIRE(storage.size()==values.size());
        TOXAL_REQUIRE(storage.is_dense()==dense && storage.run_count()==runs);
        for (int replay=0;replay<2;++replay) {
            auto cursor=storage.cursor();
            for (double v:values) TOXAL_REQUIRE(cursor.next()==v);
        }
    };
    check(std::vector<double>(131072,0.125),false,1);
    check(std::vector<double>{1,1,1,1,nearby,nearby,nearby,nearby,1,1,1,1},false,3);
    check(std::vector<double>{1,nearby,1,nearby,1,nearby,1,nearby},true,0);
    std::vector<double> values;
    for (std::size_t run=0;run<32769U;++run) {
        for (int i=0;i<4;++i) values.push_back(run%2 ? nearby : 1.0);
    }
    check(values,true,0);
}

TOXAL_TEST(transient_heat_3d_exact_nodal_capacity_mass_for_both_conductivity_paths) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.nodal_volumetric_capacity={2.0,3.0,5.0,11.0};
    // Closed-form monomial integrals on the reference tetrahedron. An
    // interpolated coefficient evaluated with degree-two quadrature fails.
    constexpr std::array<std::array<int,4>,4> numerators{{
        {{50,26,28,34}}, {{26,54,29,35}}, {{28,29,62,37}}, {{34,35,37,86}}
    }};
    for (const bool dynamic:{false,true}) {
        if (dynamic) {
            p.diffusion.cell_diffusivity.clear();
            p.time_dependent_diffusivity=[](double,double,double,double t){return 1.0+t;};
        }
        const auto prep=detail::prepare_transient_heat_3d(p,0.0);
        for (std::size_t i=0;i<4;++i) for (std::size_t j=0;j<4;++j)
            TOXAL_REQUIRE_NEAR(prep.mass->at(i,j),numerators[i][j]/720.0,1e-15);
    }
}

TOXAL_TEST(transient_heat_3d_nodal_capacity_matches_independent_temperature_and_energy) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.nodal_volumetric_capacity={2.0,3.0,2.0,2.0};
    p.diffusion.source=[](double x,double,double){return 4.0+2.0*x;};
    p.initial_temperature.assign(4,7.0);
    TransientHeat3DOptions options;
    options.time_step=0.25;
    options.steps=2;
    for (const bool dynamic:{false,true}) {
        if (dynamic) {
            p.diffusion.cell_diffusivity.clear();
            p.time_dependent_diffusivity=[](double,double,double,double t){return 1.0+t;};
        }
        for (auto scheme:{TransientHeat3DScheme::BackwardEuler,TransientHeat3DScheme::CrankNicolson}) {
            options.scheme=scheme;
            const auto result=solve_transient_heat_3d_with_balance_limit(p,1e-10,options);
            for (const auto t:result.temperature) TOXAL_REQUIRE_NEAR(t,8.0,1e-10);
            TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,3.0,1e-10);
            TOXAL_REQUIRE_NEAR(result.diagnostics.back().source_energy,0.1875,1e-11);
        }
    }
}

TOXAL_TEST(transient_heat_3d_rejects_invalid_and_conflicting_nodal_capacity) {
    auto p=unit_heat();
    p.nodal_volumetric_capacity.assign(4,2.0);
    const auto invalid=[&] { return rejects([&] { (void)solve_transient_heat_3d(p); }); };
    TOXAL_REQUIRE(invalid());
    p.cell_volumetric_capacity.clear();
    p.volumetric_capacity=[](double,double,double){return 1.0;};
    TOXAL_REQUIRE(invalid());
    p.volumetric_capacity={};
    p.time_dependent_volumetric_capacity=[](double,double,double,double){return 1.0;};
    TOXAL_REQUIRE(invalid());
    p.time_dependent_volumetric_capacity={};
    p.nodal_volumetric_capacity.pop_back();
    TOXAL_REQUIRE(invalid());
    for (double bad:{0.0,-1.0,std::numeric_limits<double>::infinity(),
                          std::numeric_limits<double>::quiet_NaN()}) {
        p.nodal_volumetric_capacity.assign(4,2.0);
        p.nodal_volumetric_capacity[2]=bad;
        TOXAL_REQUIRE(invalid());
    }
}

TOXAL_TEST(nonlinear_heat_step_3d_solves_quadratic_enthalpy_and_returns_no_trial_on_limit) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_diffusivity.clear();
    p.initial_temperature.assign(4,300.);
    p.diffusion.source=[](double,double,double){return 6.;};
    const NonlinearHeatMaterial3D material{
        [](double t){return SymmetricTensor3D{3.,4.+.1*(t-300.),5.,.2,-.3,.1};},
        [](double a,double b){return 2.+.1*((a-300.)+(b-300.));}
    };
    NonlinearHeatStep3DOptions o;
    o.start_time=.25;
    o.time_step=.5;
    o.max_abs_balance_joules=1e-9;
    o.max_iterations=1;
    const auto rejected=solve_nonlinear_heat_step_3d(p,material,o);
    TOXAL_REQUIRE(!rejected.converged && rejected.time==.25 && rejected.iterations==1);
    TOXAL_REQUIRE(rejected.temperature==p.initial_temperature && !rejected.frozen_diagnostics);
    o.max_iterations=40;
    const auto solved=solve_nonlinear_heat_step_3d(p,material,o);
    TOXAL_REQUIRE(solved.converged && solved.time==.75 && solved.iterations>1);
    TOXAL_REQUIRE(solved.frozen_diagnostics.has_value());
    for (double t:solved.temperature) {
        const double d=t-300.;
        TOXAL_REQUIRE_NEAR(d*(2.+.1*d),3.,2e-9);
    }
    TOXAL_REQUIRE_NEAR(solved.frozen_diagnostics->source_energy,.5,1e-12);
}

TOXAL_TEST(nonlinear_heat_step_3d_timings_are_opt_in_and_preserve_outcomes) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_diffusivity.clear();
    p.initial_temperature.assign(4,300.);
    p.diffusion.source=[](double,double,double){return 6.;};
    const NonlinearHeatMaterial3D material{
        [](double){return SymmetricTensor3D{3.,4.,5.,.2,-.3,.1};},
        [](double a,double b){return 2.+.1*((a-300.)+(b-300.));}
    };
    NonlinearHeatStep3DOptions options;
    options.audit_physical_storage=true;
    const auto reference=solve_nonlinear_heat_step_3d(p,material,options);
    TOXAL_REQUIRE(reference.converged && reference.physical_storage_audit && !reference.timings);
    options.collect_timings=true;
    const auto measured=solve_nonlinear_heat_step_3d(p,material,options);
    TOXAL_REQUIRE(measured.converged && measured.timings && measured.physical_storage_audit);
    TOXAL_REQUIRE(measured.temperature==reference.temperature && measured.iterations==reference.iterations);
    TOXAL_REQUIRE(measured.physical_storage_audit->balance_residual_joules==
                 reference.physical_storage_audit->balance_residual_joules);
    const auto& t=*measured.timings;
    TOXAL_REQUIRE(std::isfinite(t.total_seconds) && t.frozen_material_seconds>=0. &&
                 t.inner_seconds>=t.inner_linear_solve_seconds && t.inner_linear_solve_seconds>=0. &&
                 t.physical_audit_seconds>=0. &&
                 t.total_seconds+1e-9>=t.frozen_material_seconds+t.inner_seconds+t.physical_audit_seconds);
    TOXAL_REQUIRE(t.inner_seconds+1e-9>=t.inner_preparation_seconds+t.inner_linear_solve_seconds &&
                 t.inner_preparation_seconds+1e-9>=t.preparation_volume_seconds+t.preparation_csr_finalization_seconds &&
                 t.preparation_volume_seconds>=0. && t.preparation_csr_finalization_seconds>=0. &&
                 t.preparation_sampled_capacity_seconds==0.);
    options.max_iterations=1;
    const auto limited=solve_nonlinear_heat_step_3d(p,material,options);
    TOXAL_REQUIRE(!limited.converged && limited.timings && !limited.physical_storage_audit);
    TOXAL_REQUIRE(limited.temperature==p.initial_temperature && limited.timings->physical_audit_seconds==0.);
}

TOXAL_TEST(nonlinear_heat_step_3d_rejects_ambiguous_material_and_invalid_trial_data) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_diffusivity.clear();
    p.initial_temperature.assign(4,300.);
    NonlinearHeatMaterial3D m{
        [](double){return SymmetricTensor3D{3.,4.,5.,.2,-.3,.1};},
        [](double,double){return 1.;}
    };
    auto options=NonlinearHeatStep3DOptions{};
    const auto invalid=[&]{return rejects([&]{(void)solve_nonlinear_heat_step_3d(p,m,options);});};
    p.nodal_volumetric_capacity.assign(4,1.);
    TOXAL_REQUIRE(invalid());
    p.nodal_volumetric_capacity.clear();
    p.time_dependent_dirichlet_constraints={{0,[](double,double,double,double t){return 301.+t;}}};
    TOXAL_REQUIRE(invalid());
    p.time_dependent_dirichlet_constraints.clear();
    options.relaxation=0.;
    TOXAL_REQUIRE(invalid());
    options.relaxation=1.;
    const auto good=m.enthalpy_secant;
    m.enthalpy_secant=[](double,double){return std::numeric_limits<double>::quiet_NaN();};
    TOXAL_REQUIRE(invalid());
    m.enthalpy_secant=good;
    m.conductivity=[](double){return SymmetricTensor3D{-1.,4.,5.,0.,0.,0.};};
    TOXAL_REQUIRE(invalid());
}

TOXAL_TEST(sampled_nonlinear_heat_checks_interior_material_values_before_returning) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_diffusivity.clear();
    p.initial_temperature={300.,301.,302.,303.};
    const auto old=p.initial_temperature;
    NonlinearHeatStep3DOptions options;
    options.max_iterations=1;
    const auto conductivity=[](double){return SymmetricTensor3D{3.,4.,5.,.2,-.3,.1};};

    std::size_t samples=0;
    const NonlinearHeatMaterial3D valid{conductivity,[&](double a,double b) {
        ++samples;
        TOXAL_REQUIRE(a==b && a>300. && a<303.);
        return 2.;
    }};
    options.integrate_enthalpy_capacity=true;
    const auto trial=solve_nonlinear_heat_step_3d(p,valid,options);
    TOXAL_REQUIRE(samples==125 && !trial.converged && trial.temperature==old);
    TOXAL_REQUIRE(trial.time==options.start_time && !trial.frozen_diagnostics);

    for (const double invalid:{0.,-1.,std::numeric_limits<double>::infinity(),
                                         std::numeric_limits<double>::quiet_NaN()}) {
        std::size_t interior=0;
        const NonlinearHeatMaterial3D law{conductivity,[&](double a,double b) {
            TOXAL_REQUIRE(a==b);
            if (a!=std::trunc(a)) {
                ++interior;
                return invalid;
            }
            return 2.;
        }};
        options.integrate_enthalpy_capacity=false;
        const auto nodal=solve_nonlinear_heat_step_3d(p,law,options);
        TOXAL_REQUIRE(interior==0 && !nodal.converged && nodal.temperature==old);
        options.integrate_enthalpy_capacity=true;
        bool rejected=false;
        try {
            (void)solve_nonlinear_heat_step_3d(p,law,options);
        } catch (const std::invalid_argument& error) {
            rejected=std::string_view(error.what())==
                "Nonlinear thermal enthalpy secant must be finite and positive.";
        }
        TOXAL_REQUIRE(rejected && interior==1 && p.initial_temperature==old);
    }
}

TOXAL_TEST(adaptive_nonlinear_heat_trial_rejects_without_publishing_and_accepts_finer_ledger) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    p.diffusion.cell_diffusivity.clear();
    p.initial_temperature.assign(4,300.);
    p.diffusion.source={};
    p.time_dependent_source=[](double,double,double,double t){return 6.*(1.+t);};
    const NonlinearHeatMaterial3D material{
        [](double){return SymmetricTensor3D{3.,4.,5.,.2,-.3,.1};},
        [](double a,double b){return 2.+.1*((a-300.)+(b-300.));}
    };
    NonlinearHeatStep3DOptions o;
    o.start_time=.25;
    o.time_step=.5;
    o.max_abs_balance_joules=1e-9;
    using Status=NonlinearHeatAdaptiveStatus3D;
    const auto too_large=try_adaptive_nonlinear_heat_step_3d(p,material,1e-4,o);
    TOXAL_REQUIRE(too_large.status==Status::TemporalError && too_large.time==.25);
    TOXAL_REQUIRE(!too_large.first_half && !too_large.second_half);
    TOXAL_REQUIRE(*too_large.estimated_error_kelvin>1e-4 && too_large.suggested_time_step<.5);
    const auto accepted=try_adaptive_nonlinear_heat_step_3d(p,material,1.,o);
    TOXAL_REQUIRE(accepted.status==Status::Accepted && accepted.time==.75);
    TOXAL_REQUIRE(accepted.first_half && accepted.second_half);
    TOXAL_REQUIRE(accepted.first_half->time==.5 && accepted.second_half->time==.75);
    const auto& a=*accepted.first_half->frozen_diagnostics;
    const auto& b=*accepted.second_half->frozen_diagnostics;
    TOXAL_REQUIRE_NEAR(a.source_energy+b.source_energy,.8125,1e-12);
    const double d=accepted.second_half->temperature.front()-300.;
    TOXAL_REQUIRE_NEAR(d*(2.+.1*d)/6.,.8125,2e-9);
    TOXAL_REQUIRE(p.initial_temperature==std::vector<double>(4,300.));
    o.max_iterations=1;
    const auto capped=try_adaptive_nonlinear_heat_step_3d(p,material,1.,o);
    TOXAL_REQUIRE(capped.status==Status::NonlinearIterationLimit && capped.time==.25);
    TOXAL_REQUIRE(!capped.first_half && !capped.second_half && !capped.estimated_error_kelvin);
    TOXAL_REQUIRE(capped.suggested_time_step==.25);
    TOXAL_REQUIRE(rejects([&]{(void)try_adaptive_nonlinear_heat_step_3d(p,material,0.,o);}));
    o.start_time=1.;
    o.time_step=std::numeric_limits<double>::epsilon();
    TOXAL_REQUIRE(rejects([&]{(void)try_adaptive_nonlinear_heat_step_3d(p,material,1.,o);}));
}

TOXAL_TEST(transient_heat_3d_sparse_prescribed_keeps_node_and_callback_order) {
    using namespace toxal::fem;
    auto p=unit_heat();
    p.diffusion.source={};
    std::vector<int> order;
    p.time_dependent_dirichlet_constraints={
        {2,[&](double,double,double,double){order.push_back(20); return 0.;}},
        {0,[&](double,double,double,double){order.push_back(10); return 0.;}},
        {2,[&](double,double,double,double){order.push_back(21); return 0.;}}
    };
    p.time_dependent_dirichlet_faces.push_back({{0,1,2},[&](double x,double y,double,double){
        order.push_back(x==1. ? 12 : y==1. ? 22 : 11);
        return 0.;
    }});
    const auto prepared=detail::prepare_transient_heat_3d(p,0.);
    TOXAL_REQUIRE((order==std::vector<int>{10,11,12,20,21,22}));
    TOXAL_REQUIRE(prepared.time_dependent_prescribed.size()==6);
    TOXAL_REQUIRE((prepared.constrained==std::vector<bool>{true,true,true,false}));
    TOXAL_REQUIRE(prepared.total_load.empty() && prepared.volume_load_total==0.);
    const auto solved=solve_transient_heat_3d(p);
    TOXAL_REQUIRE(solved.diagnostics.size()==1 && solved.diagnostics.front().source_energy==0.);
}

TOXAL_TEST(transient_heat_3d_prepared_static_load_total_keeps_nodal_energy) {
    using namespace toxal::fem;
    auto p=unit_heat();
    p.diffusion.source=[](double,double,double){return 6.;};
    const auto prepared=detail::prepare_transient_heat_3d(p,0.);
    TOXAL_REQUIRE(prepared.total_load.size()==4);
    for (const double x:prepared.total_load) TOXAL_REQUIRE_NEAR(x,.25,1e-15);
    TOXAL_REQUIRE_NEAR(prepared.volume_load_total,1.,1e-15);
    TOXAL_REQUIRE(prepared.neumann_load_total==0. && prepared.ambient_load_total==0.);
    const auto solved=solve_transient_heat_3d(p);
    TOXAL_REQUIRE_NEAR(solved.diagnostics.front().source_energy,.1,1e-14);
}

TOXAL_TEST(transient_heat_3d_accepted_observer_precedes_legacy_field_and_excludes_rejections) {
    using namespace toxal::fem;
    auto p=unit_heat();
    p.diffusion.source=[](double x,double,double){return 1.+x;};
    TransientHeat3DOptions o;
    o.steps=2;
    o.retain_step_solutions=false;
    std::vector<int> order;
    std::vector<double> residuals;
    o.on_step=[&](std::size_t i,double,const auto&){order.push_back(static_cast<int>(i));};
    o.on_accepted_step=[&](std::size_t i,const auto& field,const auto& d,const auto& cg) {
        TOXAL_REQUIRE(field.size()==p.initial_temperature.size());
        TOXAL_REQUIRE_NEAR(d.time, o.time_step*static_cast<double>(i), 1e-15);
        TOXAL_REQUIRE(cg.converged && cg.solution.empty());
        residuals.push_back(d.balance_residual);
        order.push_back(-static_cast<int>(i));
    };
    const auto r=solve_transient_heat_3d(p,o);
    TOXAL_REQUIRE((order==std::vector<int>{0,-1,1,-2,2}));
    TOXAL_REQUIRE(residuals==std::vector<double>({r.diagnostics[0].balance_residual,
                                                r.diagnostics[1].balance_residual}));

    order.clear();
    o.on_accepted_step=[&](std::size_t,const auto&,const auto&,const auto&) {
        order.push_back(-1);
        throw std::invalid_argument("observer abort");
    };
    TOXAL_REQUIRE(rejects([&]{(void)solve_transient_heat_3d(p,o);}));
    TOXAL_REQUIRE((order==std::vector<int>{0,-1}));

    order.clear();
    o.solver_options.max_iterations=1;
    o.solver_options.relative_tolerance=0.;
    o.solver_options.absolute_tolerance=1e-23;
    bool nonconverged=false;
    try { (void)solve_transient_heat_3d(p,o); }
    catch (const std::runtime_error&) { nonconverged=true; }
    TOXAL_REQUIRE(nonconverged && (order==std::vector<int>{0}));
}

TOXAL_TEST(transient_heat_3d_profiles_only_accepted_steps_without_altering_fields) {
    auto p=unit_heat();
    p.diffusion.source=[](double x,double,double){return 1.+x;};
    TransientHeat3DOptions o;
    o.steps=2;
    const auto reference=solve_transient_heat_3d(p,o);
    std::vector<std::size_t> observed;
    o.on_step_timings=[&](std::size_t step,const TransientHeatStepTimings3D& t) {
        const std::array values{t.endpoint_loads_seconds, t.material_seconds, t.operator_seconds,
                                t.rhs_seconds, t.linear_solve_seconds, t.diagnostics_seconds};
        for (double v:values) TOXAL_REQUIRE(std::isfinite(v) && v>=0.);
        observed.push_back(step);
    };
    o.on_accepted_step=[&](std::size_t step,const auto&,const auto&,const auto&) {
        TOXAL_REQUIRE(observed.size()==step && observed.back()==step);
    };
    const auto result=solve_transient_heat_3d(p,o);
    TOXAL_REQUIRE(result.temperature==reference.temperature);
    for (std::size_t i=0;i<2;++i) {
        TOXAL_REQUIRE(result.linear_solvers[i].iterations==reference.linear_solvers[i].iterations);
        TOXAL_REQUIRE(result.diagnostics[i].balance_residual==reference.diagnostics[i].balance_residual);
    }
    TOXAL_REQUIRE((observed==std::vector<std::size_t>{1,2}));
    observed.clear();
    o.solver_options.max_iterations=1;
    o.solver_options.relative_tolerance=0.;
    o.solver_options.absolute_tolerance=1e-23;
    bool rejected=false;
    try { (void)solve_transient_heat_3d(p,o); }
    catch (const std::runtime_error&) { rejected=true; }
    TOXAL_REQUIRE(rejected && observed.empty());
}

TOXAL_TEST(transient_heat_3d_early_ic0_release_preserves_exact_hits_and_results) {
    using namespace toxal::fem;
    for (const bool changing : {false,true}) {
        auto p=unit_heat();
        p.cell_volumetric_capacity.clear();
        detail::TransientHeat3DStepCache* active=nullptr;
        bool option_on=false;
        std::size_t second_step_source_samples=0;
        p.time_dependent_source=[&](double x,double,double,double t) {
            if (t==.25) {
                ++second_step_source_samples;
                TOXAL_REQUIRE(active && active->cached_cg.factor_builds()==1U);
                TOXAL_REQUIRE(active->cached_cg.has_cached_factor()==!(option_on&&changing));
                TOXAL_REQUIRE(active->operators.has_value()==!(option_on&&changing));
            }
            return 1.0+x+t;
        };
        p.time_dependent_volumetric_capacity=[=](double,double,double,double t) {
            return 2.+(changing ? t : 0.);
        };
        const auto prepared=detail::prepare_transient_heat_3d(p,0.0);
        TransientHeat3DOptions o;
        o.steps=2;
        o.time_step=.125;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
        detail::TransientHeat3DStepCache reference_cache,candidate_cache;
        active=&reference_cache;
        const auto before=detail::solve_prepared_transient_heat_3d(prepared,o,p.initial_temperature,*active);
        const auto samples=second_step_source_samples;
        TOXAL_REQUIRE(samples>0U);
        second_step_source_samples=0;
        o.release_obsolete_ic0_early=true;
        option_on=true;
        active=&candidate_cache;
        const auto after=detail::solve_prepared_transient_heat_3d(prepared,o,p.initial_temperature,*active);
        TOXAL_REQUIRE(second_step_source_samples==samples);
        TOXAL_REQUIRE(before.temperature==after.temperature);
        TOXAL_REQUIRE(active->cached_cg.has_cached_factor());
        TOXAL_REQUIRE(active->cached_cg.factor_builds()==(changing ? 2U : 1U));
        for (std::size_t i=0;i<2;++i) {
            TOXAL_REQUIRE(before.linear_solvers[i].solution==after.linear_solvers[i].solution);
            TOXAL_REQUIRE(before.linear_solvers[i].iterations==after.linear_solvers[i].iterations);
            TOXAL_REQUIRE(before.linear_solvers[i].residual_norm==after.linear_solvers[i].residual_norm);
            TOXAL_REQUIRE(before.diagnostics[i].heat_content==after.diagnostics[i].heat_content);
            TOXAL_REQUIRE(before.diagnostics[i].source_energy==after.diagnostics[i].source_energy);
            TOXAL_REQUIRE(before.diagnostics[i].balance_residual==after.diagnostics[i].balance_residual);
        }
    }
}

TOXAL_TEST(transient_heat_3d_interior_mass_matches_degree_seven_simplex_moments) {
    auto p=unit_heat();
    p.cell_volumetric_capacity.clear();
    // Jacobian = 2*3*0.5 = 3. The formula on the unit reference simplex
    // is integral(lambda^alpha)=prod(alpha_i!)/(3+sum(alpha_i))!.
    p.diffusion.mesh.nodes[1].x=2.;
    p.diffusion.mesh.nodes[2].y=3.;
    p.diffusion.mesh.nodes[3].z=.5;
    const auto factorial=[](unsigned n) {
        long double value=1.;
        for (unsigned i=2;i<=n;++i) value*=i;
        return value;
    };
    const auto expected=[&](std::size_t i,std::size_t j) {
        long double result=0.;
        for (unsigned term=0;term<=5;++term) {
            std::array<unsigned,4> a{};
            ++a[i]; ++a[j];
            a[term%4]+=term;
            long double num=3.L*(term+1);
            for (auto degree:a) num*=factorial(degree);
            result+=num/factorial(5+term);
        }
        return static_cast<double>(result);
    };
    for (const auto reversed:{false,true}) {
        const auto order=reversed?Tetrahedron3D{0,2,1,3}:Tetrahedron3D{0,1,2,3};
        p.diffusion.mesh.elements[0]=order;
        std::size_t sampled=0;
        const auto capacity=[&](std::size_t e,const std::array<long double,4>& shape) {
            TOXAL_REQUIRE(e==0);
            ++sampled;
            std::array<long double,4> global{};
            for (std::size_t i=0;i<4;++i) global[order[i]]=shape[i];
            long double value=1.;
            for (unsigned term=1;term<=5;++term) {
                auto power=global[term%4];
                for (unsigned i=1;i<term;++i) power*=global[term%4];
                value+=(term+1)*power;
            }
            return static_cast<double>(value);
        };
        const auto prepared=detail::prepare_transient_heat_3d(p,0.,capacity);
        TOXAL_REQUIRE(sampled==125);
        for (std::size_t i=0;i<4;++i) for (std::size_t j=0;j<4;++j) {
            TOXAL_REQUIRE(prepared.mass->at(i,j)==prepared.mass->at(j,i));
            TOXAL_REQUIRE_NEAR(prepared.mass->at(i,j),expected(i,j),1e-15);
        }
    }
}

TOXAL_TEST(positive_tetrahedral_degree_three_rule_matches_all_barycentric_moments) {
    const int factorial[]{1,1,2,6,24,120,720};
    for (const auto& q : tetrahedron_degree_three_quadrature) {
        double total = 0.;
        TOXAL_REQUIRE(q.weight > 0.);
        for (double s : q.shape) {
            TOXAL_REQUIRE(s > 0. && s < 1.);
            total += s;
        }
        TOXAL_REQUIRE_NEAR(total, 1., 5e-16);
    }
    for (int a=0; a<=3; ++a)
        for (int b=0; a+b<=3; ++b)
            for (int c=0; a+b+c<=3; ++c)
                for (int d=0; a+b+c+d<=3; ++d) {
                    double measured = 0.;
                    for (const auto& q : tetrahedron_degree_three_quadrature) {
                        measured += q.weight * std::pow(q.shape[0],a) *
                            std::pow(q.shape[1],b) * std::pow(q.shape[2],c) *
                            std::pow(q.shape[3],d);
                    }
                    const double expected = static_cast<double>(
                        factorial[a]*factorial[b]*factorial[c]*factorial[d]) /
                        factorial[3+a+b+c+d];
                    TOXAL_REQUIRE_NEAR(measured, expected, 5e-16);
                }
}

TOXAL_TEST(transient_heat_3d_opt_in_quadratic_source_matches_independent_nodal_load) {
    constexpr double dt=.25, t0=1.;
    for (bool dynamic_conductivity : {false,true})
        for (bool reverse_orientation : {false,true})
            for (auto scheme : {TransientHeat3DScheme::BackwardEuler,
                                TransientHeat3DScheme::CrankNicolson}) {
                auto p = unit_heat();
                if (reverse_orientation) p.diffusion.mesh.elements[0] = {1,0,2,3};
                if (dynamic_conductivity) {
                    p.diffusion.cell_diffusivity.clear();
                    p.time_dependent_diffusivity = [](double,double,double,double t) {
                        return t;
                    };
                }
                p.diffusion.dirichlet_constraints = {{0,0}, {2,0}, {3,0}};
                for (const auto& face : {BoundaryFace3D{0,2,3}, BoundaryFace3D{1,2,3},
                                         BoundaryFace3D{0,1,3}, BoundaryFace3D{0,1,2}}) {
                    p.diffusion.neumann_faces.push_back({
                        face, [](double,double,double) { return 0.; }});
                }
                p.diffusion.source = [](double x,double,double) { return x*x; };
                p.diffusion.cell_source = {2.};
                std::size_t time_samples=0, old_samples=0;
                p.time_dependent_source = [&](double x,double y,double,double t) {
                    ++time_samples;
                    if (t == t0) ++old_samples;
                    return t*x*y;
                };
                TransientHeat3DOptions opts;
                opts.start_time=t0;
                opts.time_step=dt;
                opts.scheme=scheme;
                opts.solver_options.relative_tolerance=1e-14;
                const bool be=scheme==TransientHeat3DScheme::BackwardEuler;
                const double theta=be ? 1. : .5;
                // One free node with basis x in the unit reference tetrahedron.
                // int(x^3)=1/120, int(x^2*y)=1/360, int(x)=1/24,
                // consistent diagonal mass 1/60, stiffness K(t)/6.
                const double source_time=t0+theta*dt;
                const double end_k=dynamic_conductivity ? t0+dt : 1.;
                const double rhs=dt*(1./120. + source_time/360. + 2./24.);
                const double expected=rhs/(1./60. + theta*dt*end_k/6.);
                const double energy=dt*(1./60. + source_time/120. + 2./6.);
                const auto legacy=solve_transient_heat_3d(p,opts);
                TOXAL_REQUIRE(time_samples==(be ? 4U : 8U));
                TOXAL_REQUIRE(old_samples==(be ? 0U : 4U));
                TOXAL_REQUIRE_NEAR(legacy.diagnostics[0].source_energy,energy,2e-15);
                TOXAL_REQUIRE(std::abs(legacy.temperature[1]-expected)>1e-4);

                time_samples=old_samples=0;
                p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
                const auto result=solve_transient_heat_3d(p,opts);
                TOXAL_REQUIRE(time_samples==(be ? 8U : 16U));
                TOXAL_REQUIRE(old_samples==(be ? 0U : 8U));
                TOXAL_REQUIRE_NEAR(result.temperature[1],expected,4e-14);
                TOXAL_REQUIRE_NEAR(result.diagnostics[0].source_energy,energy,2e-15);
                TOXAL_REQUIRE_NEAR(result.diagnostics[0].balance_residual,0.,4e-14);
            }
}

TOXAL_TEST(transient_heat_3d_source_quadrature_validates_opt_in_callbacks) {
    auto p=unit_heat();
    p.source_quadrature=static_cast<TransientHeatSourceQuadrature3D>(-1);
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    // Its first orbit approaches tetrahedron faces more closely than the
    // default four points. Verify errors at the actual new callback points.
    p.diffusion.source=[](double x,double,double) {
        return x<.02 ? std::numeric_limits<double>::quiet_NaN() : 0.;
    };
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.diffusion.source={};
    p.time_dependent_source=[](double x,double,double,double) {
        return x<.02 ? std::numeric_limits<double>::quiet_NaN() : 0.;
    };
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
}

TOXAL_TEST(transient_heat_3d_cubic_option_leaves_cell_only_source_unchanged) {
    auto p=unit_heat();
    p.diffusion.source={};
    p.diffusion.cell_source={2.};
    const auto legacy=solve_transient_heat_3d(p);
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    const auto cubic=solve_transient_heat_3d(p);
    TOXAL_REQUIRE(legacy.temperature==cubic.temperature);
    TOXAL_REQUIRE(legacy.diagnostics[0].source_energy==cubic.diagnostics[0].source_energy);
}

TOXAL_TEST(transient_heat_3d_positive_affine_source_matches_all_cut_topologies) {
    struct Case {
        std::array<double,4> nodal;
        std::array<double,4> reference_load;
    };
    // Independent simplex divided-difference antiderivative, differentiated
    // with respect to each nodal value; coefficients computed as rationals.
    constexpr Case cases[]{
        {{-3,-2,-1,0}, {0.,0.,0.,0.}},
        {{-3,-2,-1,2}, {1./1125,1./900,1./675,103./13500}},
        {{-3,-1,1,4}, {10841./940800,1801./112000,3427./134400,54977./1176000}},
        {{-2,1,3,5}, {61253./1323000,319./4725,2641./31500,2213./22050}},
        {{1,2,3,4}, {11./120,1./10,13./120,7./60}},
        {{-2,0,0,2}, {1./240,1./120,1./120,1./48}},
        {{-2,0,1,3}, {44./3375,19./900,151./5400,391./9000}}
    };
    TransientHeat3DOptions opts;
    opts.time_step=.25;
    opts.solver_options.relative_tolerance=1e-14;
    for (const auto& scenario : cases) {
        auto p=unit_heat();
        p.diffusion.source={};
        // Uniform scale 2 and translation for a physical Jacobian of 8.
        p.diffusion.mesh.nodes={{3,-1,1},{5,-1,1},{3,1,1},{3,-1,3}};
        p.cell_positive_affine_source.resize(1);
        std::array<std::size_t,4> ids{0,1,2,3};
        do {
            p.diffusion.mesh.elements[0]=ids;
            for (std::size_t i=0; i<4; ++i)
                p.cell_positive_affine_source[0][i]=scenario.nodal[ids[i]];
            for (std::size_t free=0;free<4;++free) {
                p.diffusion.dirichlet_constraints.clear();
                for (std::size_t i=0;i<4;++i)
                    if (i!=free) p.diffusion.dirichlet_constraints.push_back({i,0.});
                const auto result=solve_transient_heat_3d(p,opts);
                const double expected=opts.time_step*8.*scenario.reference_load[free]/
                    (8./60.+opts.time_step*(free==0 ? 1. : 1./3.));
                double sum=0.;
                for (double v : scenario.reference_load) sum+=v;
                TOXAL_REQUIRE_NEAR(result.temperature[free],expected,5e-14);
                TOXAL_REQUIRE_NEAR(result.diagnostics[0].source_energy,
                                  8.*opts.time_step*sum,4e-15);
                TOXAL_REQUIRE_NEAR(result.diagnostics[0].balance_residual,0.,4e-14);
            }
        } while (std::next_permutation(ids.begin(),ids.end()));
    }
}

TOXAL_TEST(transient_heat_3d_positive_affine_source_recovers_unsampled_heat) {
    auto p=unit_heat();
    p.diffusion.cell_diffusivity.clear();
    p.time_dependent_diffusivity=[](double,double,double,double t) { return 1.+t; };
    p.diffusion.dirichlet_constraints={{0,0.},{2,0.},{3,0.}};
    p.diffusion.source=[](double x,double,double) { return std::max(x-.75,0.); };
    TransientHeat3DOptions opts;
    opts.time_step=.25;
    const auto disabled=solve_transient_heat_3d(p,opts);
    TOXAL_REQUIRE(disabled.temperature[1]==0.);
    TOXAL_REQUIRE(disabled.diagnostics[0].source_energy==0.);
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    const auto cubic=solve_transient_heat_3d(p,opts);
    TOXAL_REQUIRE(cubic.temperature[1]==0.);
    TOXAL_REQUIRE(cubic.diagnostics[0].source_energy==0.);
    p.diffusion.source={};
    p.cell_positive_affine_source={{{-.75,.25,-.75,-.75}}};
    // Static clipped source contributes alongside these unrelated sources.
    p.diffusion.cell_source={2.};
    p.time_dependent_source=[](double,double,double,double t) { return t; };
    const auto cut=solve_transient_heat_3d(p,opts);
    // Integrate over x in [3/4, 1] with cross-section (1-x)^2/2.
    constexpr double active_energy=.25/6144.;
    constexpr double active_nodal=.75/6144.+1./61440.;
    const double expected=opts.time_step*(active_nodal+2.25/24.)/
                          (1./60.+opts.time_step*1.25/6.);
    TOXAL_REQUIRE_NEAR(cut.temperature[1],expected,8e-15);
    TOXAL_REQUIRE_NEAR(cut.diagnostics[0].source_energy,active_energy+.25*2.25/6.,1e-15);
    TOXAL_REQUIRE_NEAR(cut.diagnostics[0].balance_residual,0.,1e-14);
}

TOXAL_TEST(transient_heat_3d_positive_affine_source_is_cell_local_and_validated) {
    auto p=unit_heat();
    p.diffusion.source={};
    p.diffusion.mesh.nodes.push_back({0.,0.,-1.});
    p.diffusion.mesh.elements.push_back({0,2,1,4});
    p.diffusion.cell_diffusivity={1.,1.};
    p.cell_volumetric_capacity={1.,1.};
    p.initial_temperature.push_back(0.);
    p.cell_positive_affine_source={{{-.75,.25,-.75,-.75}}};
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.cell_positive_affine_source.push_back({0.,0.,0.,std::numeric_limits<double>::infinity()});
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.cell_positive_affine_source[1]={-1.,-1.,-1.,-1.};
    TransientHeat3DOptions opts;
    opts.time_step=.25;
    opts.solver_options.relative_tolerance=1e-14;
    const auto r=solve_transient_heat_3d(p,opts);
    // The source is confined to cell 0 despite a different field at shared nodes.
    TOXAL_REQUIRE_NEAR(r.diagnostics[0].source_energy,.25/6144.,1e-17);
    TOXAL_REQUIRE_NEAR(r.diagnostics[0].heat_content,.25/6144.,1e-17);
    TOXAL_REQUIRE_NEAR(r.diagnostics[0].balance_residual,0.,1e-17);
}

TOXAL_TEST(transient_heat_3d_nodal_positive_source_matches_element_local_values) {
    auto by_cell=unit_heat();
    by_cell.diffusion.mesh.nodes.push_back({0.25,0.125,-1.});
    by_cell.diffusion.mesh.elements.push_back({2,0,1,4});
    by_cell.initial_temperature={1.,2.,3.,4.,5.};
    by_cell.cell_volumetric_capacity={1.,2.};
    by_cell.diffusion.dirichlet_constraints={{0,1.}};
    by_cell.time_dependent_source=[](double x,double,double z,double t) { return x*z-t; };
    by_cell.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    constexpr std::array values{-2.,3.,-1.25,1.5,-.25};
    for (const auto& cell:by_cell.diffusion.mesh.elements)
        by_cell.cell_positive_affine_source.push_back(
            {values[cell[0]],values[cell[1]],values[cell[2]],values[cell[3]]});
    auto by_node=by_cell;
    by_node.cell_positive_affine_source.clear();
    by_node.nodal_positive_affine_source.assign(values.begin(),values.end());
    TransientHeat3DOptions opts;
    opts.time_step=.25;
    opts.steps=3;
    opts.solver_options.relative_tolerance=1e-14;
    for (bool dynamic : {false,true}) {
        for (auto p : {&by_cell,&by_node}) {
            if (dynamic) {
                p->diffusion.cell_diffusivity.clear();
                p->time_dependent_diffusivity=[](double,double,double,double t) {return 1.+t;};
            } else {
                p->diffusion.cell_diffusivity={1.,1.5};
            }
        }
        for (auto scheme : {TransientHeat3DScheme::BackwardEuler,
                            TransientHeat3DScheme::CrankNicolson}) {
            opts.scheme=scheme;
            const auto a=solve_transient_heat_3d(by_cell,opts);
            const auto b=solve_transient_heat_3d(by_node,opts);
            TOXAL_REQUIRE(a.temperature==b.temperature);
            for (std::size_t i=0;i<opts.steps;++i) {
                TOXAL_REQUIRE(a.linear_solvers[i].solution==b.linear_solvers[i].solution);
                TOXAL_REQUIRE(a.diagnostics[i].source_energy==b.diagnostics[i].source_energy);
                TOXAL_REQUIRE(a.diagnostics[i].heat_content==b.diagnostics[i].heat_content);
                TOXAL_REQUIRE(a.diagnostics[i].dirichlet_energy==b.diagnostics[i].dirichlet_energy);
                TOXAL_REQUIRE(a.diagnostics[i].balance_residual==b.diagnostics[i].balance_residual);
            }
        }
    }
}

TOXAL_TEST(transient_heat_3d_nodal_positive_source_rejects_invalid_representations) {
    auto p=unit_heat();
    p.nodal_positive_affine_source={0.,-1.,2.};
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.nodal_positive_affine_source.push_back(std::numeric_limits<double>::quiet_NaN());
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.nodal_positive_affine_source.back()=0.;
    p.cell_positive_affine_source={{{0.,0.,0.,0.}}};
    TOXAL_REQUIRE(rejects([&] { (void)solve_transient_heat_3d(p); }));
    p.cell_positive_affine_source.clear();
    p.nodal_positive_affine_source={-1.,0.,-1.,0.};
    const auto skipped=solve_transient_heat_3d(p);
    TOXAL_REQUIRE(skipped.diagnostics[0].source_energy==0.);
    TOXAL_REQUIRE(skipped.temperature==p.initial_temperature);
}


// One positive corner has cut ratio p/(p+q). Integrating its affine
// source on the surviving tetrahedron gives total heat J*p*r^3/24.
// The opposite P1 moments are J*p*r^4/120 each.
TOXAL_TEST(positive_affine_source_preserves_representable_load_with_narrow_intermediates) {
    using toxal::fem::detail::integrate_positive_affine_source_impl;
    using toxal::fem::detail::integrate_positive_affine_source_selected;
    const double p=std::ldexp(1.,-160), q=std::ldexp(1.,200);
    const double jac=std::ldexp(1.,1000);
    const double total=std::ldexp(1./24.,-240);
    const double inactive=std::ldexp(1./120.,-600);
    // Controlled reproduction of the former binary64 intermediate path.
    const auto prior=integrate_positive_affine_source_impl<double>({p,-q,-q,-q},jac);
    TOXAL_REQUIRE((prior==std::array<double,4>{}));
    for (unsigned corner=0; corner<4; ++corner) {
        std::array<double,4> source{-q,-q,-q,-q};
        source[corner]=p;
        const auto repaired=integrate_positive_affine_source_selected<double>(source,jac);
        const auto native=toxal::fem::detail::integrate_positive_affine_source_3d(source,jac);
        for (unsigned i=0; i<4; ++i) {
            const double expected=i==corner ? total : inactive;
            TOXAL_REQUIRE_NEAR(repaired[i]/expected,1.,2e-15);
            TOXAL_REQUIRE_NEAR(native[i]/expected,1.,2e-15);
        }
    }
}

TOXAL_TEST(positive_affine_source_scaled_prisms_retain_independent_moments) {
    using toxal::fem::detail::integrate_positive_affine_source_selected;
    const double p=std::ldexp(1.,-160), q=std::ldexp(1.,200);
    const double jac=std::ldexp(1.,1000);
    // With two equal positive corners, the aggregate weight of the two
    // negative corners has beta density 6*s*(1-s). On s in [0,r], integrate
    // p*(1-s/r) against that density and the unit-simplex Jacobian / 6.
    const auto two=integrate_positive_affine_source_selected<double>({p,-q,p,-q},jac);
    const double active_two=std::ldexp(1./12.,120);
    const double inactive_two=std::ldexp(1./24.,-240);
    for (unsigned i=0; i<4; ++i)
        TOXAL_REQUIRE_NEAR(two[i]/(i%2==0 ? active_two : inactive_two),1.,2e-15);
    // One negative vertex has beta density 3*(1-s)^2. With three equal
    // positive corners the leading active moment is J*p*r/12, and the
    // inactive moment J*p*r^2/12; omitted O(r) corrections round away.
    const auto three=integrate_positive_affine_source_selected<double>({p,p,-q,p},jac);
    for (unsigned i=0; i<4; ++i)
        TOXAL_REQUIRE_NEAR(three[i]/std::ldexp(1./12.,i==2 ? 120 : 480),1.,2e-15);
}

TOXAL_TEST(transient_heat_3d_records_representable_heat_from_an_extreme_cut) {
    auto problem=unit_heat();
    problem.diffusion.source={};
    problem.diffusion.dirichlet_constraints={{0,0.},{1,0.},{2,0.},{3,0.}};
    const double p=std::ldexp(1.,650), q=std::ldexp(1.,1010);
    problem.nodal_positive_affine_source={p,-q,-q,-q};
    TransientHeat3DOptions opts;
    opts.time_step=.25;
    const auto run=solve_transient_heat_3d(problem,opts);
    const double expected=std::ldexp(1./24.,-432);
    TOXAL_REQUIRE_NEAR(run.diagnostics[0].source_energy/expected,1.,2e-15);
    TOXAL_REQUIRE_NEAR(run.diagnostics[0].dirichlet_energy/expected,-1.,2e-15);
    TOXAL_REQUIRE(run.diagnostics[0].heat_content==0.);
    TOXAL_REQUIRE(run.diagnostics[0].balance_residual==0.);
}
