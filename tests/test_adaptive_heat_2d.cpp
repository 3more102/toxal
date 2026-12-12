#include "test_framework.hpp"

#include "toxal/fem/adaptive_heat_2d.hpp"
#include "toxal/fem/triangle_p1.hpp"

#include <cmath>
#include <functional>
#include <map>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using toxal::fem::AdaptiveHeat2DOptions;
using toxal::fem::H1TriangleOrder;
using toxal::fem::TransientHeat2DProblem;
using toxal::fem::TransientTimeScheme;

TransientHeat2DProblem base_problem(std::size_t subdivisions = 2U) {
    auto generated = toxal::fem::make_rectangle_mesh_2d(
        0.0, 1.0, 0.0, 1.0, subdivisions, subdivisions
    );
    TransientHeat2DProblem problem;
    problem.mesh = std::move(generated.mesh);
    problem.volumetric_capacity = [](double, double) { return 1.0; };
    problem.conductivity = [](double, double) { return 1.0; };
    problem.source = [](double, double, double) { return 0.0; };
    problem.initial_temperature = [](double, double) { return 0.0; };
    return problem;
}

void set_boundary_trace(
    TransientHeat2DProblem& problem,
    const toxal::fem::TransientScalarField2D& prescribed
) {
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> incidence;
    for (const auto& triangle : problem.mesh.elements) {
        ++incidence[std::minmax(triangle[0], triangle[1])];
        ++incidence[std::minmax(triangle[1], triangle[2])];
        ++incidence[std::minmax(triangle[2], triangle[0])];
    }
    for (const auto& [edge, number] : incidence) {
        if (number == 1U) {
            problem.dirichlet_edges.push_back({
                {edge.first, edge.second}, prescribed
            });
        }
    }
}

toxal::fem::BoundaryEdge2D first_exterior_edge(
    const toxal::fem::TriangleMesh2D& mesh
) {
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> incidence;
    for (const auto& triangle : mesh.elements) {
        ++incidence[std::minmax(triangle[0], triangle[1])];
        ++incidence[std::minmax(triangle[1], triangle[2])];
        ++incidence[std::minmax(triangle[2], triangle[0])];
    }
    for (const auto& [edge, count] : incidence) {
        if (count == 1U) return {edge.first, edge.second};
    }
    throw std::runtime_error("Test mesh has no exterior edge.");
}

TransientHeat2DProblem cubic_manufactured_problem() {
    auto problem = base_problem(3U);
    // Exact P2 space/time solution u=t^3*x*(1-x).
    problem.source = [](double x, double, double t) {
        return 3.0 * t * t * x * (1.0 - x) + 2.0 * t * t * t;
    };
    set_boundary_trace(problem, [](double x, double, double t) {
        return t * t * t * x * (1.0 - x);
    });
    return problem;
}

double final_rms_error(
    const TransientHeat2DProblem& problem,
    const toxal::fem::AdaptiveHeat2DResult& result,
    H1TriangleOrder order,
    const toxal::fem::SpatialScalarField2D& expected
) {
    toxal::fem::H1FunctionSpace2D space(problem.mesh, order);
    const auto target = space.interpolate(expected);
    TOXAL_REQUIRE(target.size() == result.temperature.size());
    double sum = 0.0;
    for (std::size_t i = 0; i < target.size(); ++i) {
        const double delta = result.temperature[i] - target[i];
        sum += delta * delta;
    }
    return std::sqrt(sum / static_cast<double>(target.size()));
}

} // namespace

TOXAL_TEST(transient_heat_start_time_and_exact_dof_restart_p1_p2) {
    for (const auto order : {H1TriangleOrder::P1, H1TriangleOrder::P2}) {
        auto problem = base_problem();
        toxal::fem::H1FunctionSpace2D space(problem.mesh, order);
        problem.initial_dof_values = space.interpolate(
            [](double x, double y) { return x + y + 2.0; }
        );
        problem.initial_temperature = {};
        problem.source = [](double, double, double) { return 1.0; };
        set_boundary_trace(problem, [](double x, double y, double t) {
            return x + y + t;
        });
        toxal::fem::TransientHeat2DOptions opts;
        opts.order = order;
        opts.scheme = TransientTimeScheme::CrankNicolson;
        opts.start_time = 2.0;
        opts.time_step = 0.2;
        opts.steps = 3U;
        const auto result = toxal::fem::solve_transient_heat_2d(problem, opts);
        TOXAL_REQUIRE_NEAR(result.final_time, 2.6, 1.0e-12);
        TOXAL_REQUIRE(result.diagnostics.size() == 3U);
        TOXAL_REQUIRE_NEAR(result.diagnostics.front().time, 2.2, 1.0e-12);
        const auto expected = space.interpolate(
            [](double x, double y) { return x + y + 2.6; }
        );
        for (std::size_t i = 0; i < expected.size(); ++i) {
            TOXAL_REQUIRE_NEAR(result.temperature[i], expected[i], 2.0e-9);
        }
    }
}

TOXAL_TEST(adaptive_heat_preserves_constant_p1_p2_with_zero_flux) {
    for (const auto order : {H1TriangleOrder::P1, H1TriangleOrder::P2}) {
        auto problem = base_problem();
        problem.initial_temperature = [](double, double) { return 3.25; };
        AdaptiveHeat2DOptions opts;
        opts.order = order;
        opts.end_time = 0.75;
        opts.initial_step = 0.07;
        opts.max_step = 0.25;
        opts.absolute_tolerance = 1.0e-7;
        const auto result = toxal::fem::solve_adaptive_heat_2d(problem, opts);
        TOXAL_REQUIRE_NEAR(result.final_time, opts.end_time, 1.0e-14);
        TOXAL_REQUIRE(result.accepted_steps >= 1U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        TOXAL_REQUIRE(result.diagnostics.size() == result.accepted_steps);
        TOXAL_REQUIRE(result.substep_solvers.size() == 2U * result.accepted_steps);
        for (const double value : result.temperature) {
            TOXAL_REQUIRE_NEAR(value, 3.25, 1.0e-9);
        }
        for (const auto& d : result.diagnostics) {
            TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 2.0e-9);
        }
    }
}

TOXAL_TEST(adaptive_heat_crank_nicolson_rejects_large_steps_and_refines) {
    const auto problem = cubic_manufactured_problem();
    AdaptiveHeat2DOptions coarse;
    coarse.order = H1TriangleOrder::P2;
    coarse.scheme = TransientTimeScheme::CrankNicolson;
    coarse.end_time = 1.0;
    coarse.initial_step = 0.75;
    coarse.max_step = 0.75;
    coarse.min_step = 1.0e-5;
    coarse.absolute_tolerance = 1.0e-3;
    coarse.relative_tolerance = 0.0;

    AdaptiveHeat2DOptions fine = coarse;
    fine.absolute_tolerance = 1.0e-6;
    fine.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto loose = toxal::fem::solve_adaptive_heat_2d(problem, coarse);
    const auto strict = toxal::fem::solve_adaptive_heat_2d(problem, fine);

    TOXAL_REQUIRE_NEAR(loose.final_time, 1.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(strict.final_time, 1.0, 1.0e-14);
    TOXAL_REQUIRE(strict.rejected_steps > 0U);
    TOXAL_REQUIRE(strict.accepted_steps > loose.accepted_steps);
    TOXAL_REQUIRE(strict.full_step_base_operator_builds > 1U);
    TOXAL_REQUIRE(strict.half_step_base_operator_builds > 1U);
    TOXAL_REQUIRE(strict.full_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE(strict.half_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE(strict.attempts.size() ==
        strict.accepted_steps + strict.rejected_steps);
    double previous_time = -1.0;
    for (const auto& attempt : strict.attempts) {
        TOXAL_REQUIRE(attempt.start_time >= previous_time);
        previous_time = attempt.start_time;
        if (attempt.accepted) {
            TOXAL_REQUIRE(attempt.normalized_error <= 1.0);
        } else {
            TOXAL_REQUIRE(attempt.normalized_error > 1.0);
        }
    }
    for (const auto& d : strict.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 2.0e-8);
    }
    const auto exact = [](double x, double) { return x * (1.0 - x); };
    const double loose_error = final_rms_error(
        problem, loose, H1TriangleOrder::P2, exact
    );
    const double strict_error = final_rms_error(
        problem, strict, H1TriangleOrder::P2, exact
    );
    TOXAL_REQUIRE(loose_error > strict_error);
    TOXAL_REQUIRE(strict_error < 5.0e-5);
}

TOXAL_TEST(adaptive_heat_backward_euler_handles_time_dependent_source) {
    auto problem = base_problem(2U);
    std::size_t capacity_samples = 0U;
    std::size_t conductivity_samples = 0U;
    problem.volumetric_capacity = [&](double, double) {
        ++capacity_samples;
        return 1.0;
    };
    problem.conductivity = [&](double, double) {
        ++conductivity_samples;
        return 1.0;
    };
    // Exact uniform solution u=t^2 (unit volumetric capacity, zero grad).
    problem.source = [](double, double, double t) { return 2.0 * t; };
    AdaptiveHeat2DOptions opts;
    opts.order = H1TriangleOrder::P1;
    opts.scheme = TransientTimeScheme::BackwardEuler;
    opts.end_time = 0.8;
    opts.initial_step = 0.4;
    opts.max_step = 0.4;
    opts.min_step = 1.0e-5;
    opts.absolute_tolerance = 2.0e-4;
    opts.relative_tolerance = 0.0;
    const auto result = toxal::fem::solve_adaptive_heat_2d(problem, opts);
    TOXAL_REQUIRE(result.accepted_steps > 2U);
    TOXAL_REQUIRE(result.rejected_steps > 0U);
    TOXAL_REQUIRE_NEAR(result.final_time, 0.8, 1.0e-14);
    for (const double temperature : result.temperature) {
        TOXAL_REQUIRE_NEAR(temperature, 0.64, 0.03);
    }
    for (const auto& d : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 2.0e-9);
    }

    // Compare with one explicit FEM assembly: rejected adaptive trials must
    // not resample static material fields or rebuild their spatial operators.
    auto reference = base_problem(2U);
    std::size_t expected_capacity_samples = 0U;
    std::size_t expected_conductivity_samples = 0U;
    reference.volumetric_capacity = [&](double, double) {
        ++expected_capacity_samples;
        return 1.0;
    };
    reference.conductivity = [&](double, double) {
        ++expected_conductivity_samples;
        return 1.0;
    };
    (void)toxal::fem::assemble_scalar_h1_operators_2d(
        reference.mesh, H1TriangleOrder::P1,
        reference.volumetric_capacity, reference.conductivity
    );
    TOXAL_REQUIRE(capacity_samples == expected_capacity_samples);
    TOXAL_REQUIRE(conductivity_samples == expected_conductivity_samples);
}

TOXAL_TEST(adaptive_heat_rejects_invalid_tolerance_and_time_window) {
    auto problem = base_problem(1U);
    AdaptiveHeat2DOptions opts;
    opts.end_time = opts.start_time;
    bool bad_interval = false;
    try {
        static_cast<void>(toxal::fem::solve_adaptive_heat_2d(problem, opts));
    } catch (const std::invalid_argument&) {
        bad_interval = true;
    }
    TOXAL_REQUIRE(bad_interval);
    opts.end_time = 1.0;
    opts.absolute_tolerance = 0.0;
    bool bad_tolerance = false;
    try {
        static_cast<void>(toxal::fem::solve_adaptive_heat_2d(problem, opts));
    } catch (const std::invalid_argument&) {
        bad_tolerance = true;
    }
    TOXAL_REQUIRE(bad_tolerance);
}

TOXAL_TEST(adaptive_heat_enforces_maximum_trial_attempts) {
    auto problem = cubic_manufactured_problem();
    AdaptiveHeat2DOptions opts;
    opts.order = H1TriangleOrder::P2;
    opts.end_time = 1.0;
    opts.initial_step = 0.75;
    opts.max_step = 0.75;
    opts.absolute_tolerance = 1.0e-10;
    opts.relative_tolerance = 0.0;
    opts.max_attempts = 1U;
    bool exhausted = false;
    try {
        static_cast<void>(toxal::fem::solve_adaptive_heat_2d(problem, opts));
    } catch (const std::runtime_error&) {
        exhausted = true;
    }
    TOXAL_REQUIRE(exhausted);
}

TOXAL_TEST(adaptive_heat_rejects_nonfinite_restart_state) {
    auto problem = base_problem(1U);
    toxal::fem::H1FunctionSpace2D space(problem.mesh, H1TriangleOrder::P1);
    problem.initial_dof_values = space.interpolate([](double, double) { return 1.0; });
    problem.initial_dof_values[0] = std::numeric_limits<double>::infinity();
    bool rejected = false;
    try {
        static_cast<void>(toxal::fem::solve_adaptive_heat_2d(problem));
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}


TOXAL_TEST(adaptive_heat_2d_prepares_material_operators_once_and_reuses_ic0) {
    auto problem = base_problem(2U);
    problem.initial_temperature = [](double, double) { return 3.25; };

    std::size_t capacity_samples = 0U;
    std::size_t conductivity_samples = 0U;
    problem.volumetric_capacity = [&](double, double) {
        ++capacity_samples;
        return 1.0;
    };
    problem.conductivity = [&](double, double) {
        ++conductivity_samples;
        return 1.0;
    };

    AdaptiveHeat2DOptions options;
    options.order = H1TriangleOrder::P2;
    options.scheme = TransientTimeScheme::CrankNicolson;
    options.end_time = 0.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 1.0e-7;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-12;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto result = toxal::fem::solve_adaptive_heat_2d(problem, options);
    TOXAL_REQUIRE(result.accepted_steps == 4U);
    TOXAL_REQUIRE(result.rejected_steps == 0U);
    TOXAL_REQUIRE(result.full_step_base_operator_builds == 1U);
    TOXAL_REQUIRE(result.half_step_base_operator_builds == 1U);
    TOXAL_REQUIRE(result.full_step_ic0_factor_builds == 1U);
    TOXAL_REQUIRE(result.half_step_ic0_factor_builds == 1U);
    const std::size_t expected_samples =
        problem.mesh.elements.size() * toxal::fem::triangle_degree_four_quadrature.size();
    TOXAL_REQUIRE(capacity_samples == expected_samples);
    TOXAL_REQUIRE(conductivity_samples == expected_samples);
    for (const double value : result.temperature) {
        TOXAL_REQUIRE_NEAR(value, 3.25, 1.0e-10);
    }
    for (const auto& diagnostic : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 1.0e-9);
    }
}

TOXAL_TEST(adaptive_heat_2d_reuses_base_operator_but_rebuilds_time_varying_robin_factor) {
    auto problem = base_problem(1U);
    problem.initial_temperature = [](double, double) { return 10.0; };
    problem.robin_edges.push_back({
        first_exterior_edge(problem.mesh),
        [](double, double, double time) { return 1.0 + time; },
        [](double, double, double) { return 0.0; }
    });

    AdaptiveHeat2DOptions options;
    options.scheme = TransientTimeScheme::BackwardEuler;
    // Binary-exact increments avoid a rounded final remainder that would
    // legitimately select a distinct dt-dependent base operator.
    options.end_time = 0.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 10.0;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-12;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto result = toxal::fem::solve_adaptive_heat_2d(problem, options);
    TOXAL_REQUIRE(result.accepted_steps == 4U);
    TOXAL_REQUIRE(result.rejected_steps == 0U);
    TOXAL_REQUIRE(result.full_step_base_operator_builds == 1U);
    TOXAL_REQUIRE(result.half_step_base_operator_builds == 1U);
    TOXAL_REQUIRE(result.full_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE(result.half_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE_NEAR(result.final_time, options.end_time, 1.0e-14);
    for (const auto& diagnostic : result.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2.0e-9);
    }
}

TOXAL_TEST(adaptive_heat_2d_integrates_actual_rounded_time_intervals) {
    for (const auto scheme : {
         TransientTimeScheme::BackwardEuler, TransientTimeScheme::CrankNicolson
    }) {
        auto problem = base_problem();
        const double start = std::ldexp(1.0, 53);
        std::vector<double> source_times;
        problem.source = [&](double, double, double time) {
            source_times.push_back(time - start);
            return 10.0;
        };
        problem.initial_temperature = [](double, double) { return 300.0; };

        AdaptiveHeat2DOptions options;
        options.scheme = scheme;
        options.start_time = start;
        options.end_time = start + 6.0;
        options.initial_step = 5.5;
        options.max_step = 8.0;
        // This test isolates time-coordinate consistency from the LTE gate.
        options.absolute_tolerance = 20.0;
        options.relative_tolerance = 0.0;
        options.solver_options.relative_tolerance = 1.0e-13;

        const auto result = toxal::fem::solve_adaptive_heat_2d(problem, options);
        TOXAL_REQUIRE(result.accepted_steps == 1U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        TOXAL_REQUIRE(result.attempts.size() == 1U);
        TOXAL_REQUIRE(result.diagnostics.size() == 1U);
        for (const double temperature : result.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 360.0, 1.0e-9);
        }
        TOXAL_REQUIRE(result.attempts.front().attempted_step == 6.0);
        TOXAL_REQUIRE(result.final_time == start + 6.0);
        const auto& diagnostic = result.diagnostics.front();
        TOXAL_REQUIRE(diagnostic.time == result.final_time);
        TOXAL_REQUIRE_NEAR(diagnostic.source_energy, 60.0, 1.0e-9);
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 1.0e-9);
        TOXAL_REQUIRE(result.substep_solvers.size() == 2U);
        TOXAL_REQUIRE(std::find(source_times.begin(), source_times.end(), 2.0) != source_times.end());
        TOXAL_REQUIRE(std::find(source_times.begin(), source_times.end(), 4.0) == source_times.end());
    }
}

TOXAL_TEST(adaptive_heat_2d_rejects_time_interval_without_representable_midpoint) {
    auto problem = base_problem();
    bool sampled_source = false;
    problem.source = [&](double, double, double) {
        sampled_source = true;
        return 0.0;
    };
    AdaptiveHeat2DOptions options;
    options.start_time = std::ldexp(1.0, 53);
    options.end_time = options.start_time + 2.0;
    options.initial_step = 2.0;
    options.max_step = 2.0;
    bool rejected = false;
    try {
        (void)toxal::fem::solve_adaptive_heat_2d(problem, options);
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).find("representable midpoint") != std::string_view::npos;
    }
    TOXAL_REQUIRE(rejected);
    TOXAL_REQUIRE(!sampled_source);
}

TOXAL_TEST(adaptive_heat_2d_scales_unequal_backward_euler_error) {
    auto problem = base_problem();
    const double start = std::ldexp(1.0, 53);
    problem.source = [start](double, double, double time) {
        return time - start;
    };
    AdaptiveHeat2DOptions options;
    options.scheme = TransientTimeScheme::BackwardEuler;
    options.start_time = start;
    options.end_time = start + 6.0;
    options.initial_step = 5.5;
    options.max_step = 8.0;
    options.absolute_tolerance = 20.0;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;

    const auto result = toxal::fem::solve_adaptive_heat_2d(problem, options);
    TOXAL_REQUIRE(result.accepted_steps == 1U);
    TOXAL_REQUIRE(result.attempts.size() == 1U);
    TOXAL_REQUIRE(result.diagnostics.size() == 1U);
    // u'=t-start gives 18 J exactly, 36 J for one BE step and
    // 28 J for BE over represented intervals of 2 and 4 seconds.
    TOXAL_REQUIRE_NEAR(result.diagnostics.front().source_energy, 28.0, 1.0e-9);
    for (const double temperature : result.temperature) {
        TOXAL_REQUIRE_NEAR(temperature, 28.0, 1.0e-9);
    }
    TOXAL_REQUIRE_NEAR(result.attempts.front().normalized_error, 0.5, 1.0e-10);
}
