#include "test_framework.hpp"
#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace toxal::fem;

TransientHeat3DProblem tetra_problem() {
    TransientHeat3DProblem problem;
    problem.diffusion.mesh = {
        {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}}, {{0,1,2,3}}
    };
    problem.diffusion.cell_diffusivity = {1.0};
    problem.cell_volumetric_capacity = {1.0};
    problem.initial_temperature = {0.0, 0.0, 0.0, 10.0};
    problem.diffusion.dirichlet_constraints = {{0,0}, {1,0}, {2,0}};
    return problem;
}

template<class F>
bool rejects_invalid(F&& function) {
    try { function(); }
    catch (const std::invalid_argument&) { return true; }
    return false;
}

} // namespace

TOXAL_TEST(adaptive_heat_3d_exact_uniform_source_and_energy) {
    auto p = tetra_problem();
    p.diffusion.dirichlet_constraints.clear();
    p.cell_volumetric_capacity = {4.0};
    p.diffusion.source = [](double, double, double) { return 8.0; };
    p.initial_temperature = {300.0,300.0,300.0,300.0};
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        AdaptiveHeat3DOptions options;
        options.scheme = scheme;
        options.start_time = 2.5;
        options.end_time = 3.5;
        options.initial_step = 0.25;
        options.max_step = 0.4;
        options.absolute_tolerance = 1e-7;
        options.relative_tolerance = 0.0;
        options.solver_options.relative_tolerance = 1e-12;
        const auto result = solve_adaptive_heat_3d(p, options);
        TOXAL_REQUIRE_NEAR(result.final_time, 3.5, 1e-13);
        TOXAL_REQUIRE(result.accepted_steps >= 3U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        TOXAL_REQUIRE(result.diagnostics.size() == result.accepted_steps);
        TOXAL_REQUIRE(result.substep_solvers.size() == 2U * result.accepted_steps);
        TOXAL_REQUIRE(result.attempts.size() == result.accepted_steps);
        for (const double temperature : result.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 302.0, 3e-8);
        }
        double total_source = 0.0;
        double previous_time = options.start_time;
        for (const auto& d : result.diagnostics) {
            TOXAL_REQUIRE(d.time > previous_time);
            previous_time = d.time;
            total_source += d.source_energy;
            TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 2e-9);
        }
        TOXAL_REQUIRE_NEAR(total_source, 8.0 / 6.0, 2e-11);
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          4.0 * 302.0 / 6.0, 3e-8);
    }
}


TOXAL_TEST(adaptive_heat_3d_time_dependent_uniform_source_uses_cn_quadrature) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.diffusion.source = {};
    problem.diffusion.cell_source.clear();
    problem.cell_volumetric_capacity = {2.0};
    problem.initial_temperature.assign(4U, 300.0);
    problem.time_dependent_source =
        [](double, double, double, double time) { return time; };

    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.start_time = 2.0;
    options.end_time = 3.0;
    options.initial_step = 0.1;
    options.min_step = 0.1;
    options.max_step = 0.1;
    options.absolute_tolerance = 1.0e-6;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-12;

    const auto result = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(result.accepted_steps == 10U);
    TOXAL_REQUIRE(result.rejected_steps == 0U);
    TOXAL_REQUIRE_NEAR(result.final_time, 3.0, 1.0e-14);
    for (const double temperature : result.temperature) {
        TOXAL_REQUIRE_NEAR(temperature, 301.25, 2.0e-9);
    }
    double total_source_energy = 0.0;
    for (const auto& diagnostic : result.diagnostics) {
        total_source_energy += diagnostic.source_energy;
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2.0e-9);
    }
    TOXAL_REQUIRE_NEAR(total_source_energy, 5.0 / 12.0, 2.0e-11);
}

TOXAL_TEST(adaptive_heat_3d_tolerance_controls_decay_error) {
    const auto p = tetra_problem();
    AdaptiveHeat3DOptions loose;
    loose.scheme = TransientHeat3DScheme::BackwardEuler;
    loose.end_time = 0.2;
    loose.initial_step = 0.2;
    loose.max_step = 0.2;
    loose.min_step = 1e-5;
    loose.absolute_tolerance = 0.15;
    loose.relative_tolerance = 0.0;
    loose.solver_options.relative_tolerance = 1e-13;
    auto tight = loose;
    tight.absolute_tolerance = 0.002;

    const auto coarse = solve_adaptive_heat_3d(p, loose);
    const auto fine = solve_adaptive_heat_3d(p, tight);
    const double exact = 10.0 * std::exp(-2.0);
    const double coarse_error = std::abs(coarse.temperature[3] - exact);
    const double fine_error = std::abs(fine.temperature[3] - exact);
    TOXAL_REQUIRE(fine.rejected_steps > 0U);
    TOXAL_REQUIRE(fine.accepted_steps > coarse.accepted_steps);
    TOXAL_REQUIRE(fine_error < coarse_error);
    TOXAL_REQUIRE(fine_error < 0.05);
    TOXAL_REQUIRE_NEAR(fine.final_time, 0.2, 1e-14);
    TOXAL_REQUIRE_NEAR(fine.temperature[0], 0.0, 1e-14);
    for (const auto& a : fine.attempts) {
        TOXAL_REQUIRE(std::isfinite(a.normalized_error));
        TOXAL_REQUIRE(a.accepted == (a.normalized_error <= 1.0));
    }
}

TOXAL_TEST(adaptive_heat_3d_cn_restart_and_conservation) {
    auto p = tetra_problem();
    p.diffusion.dirichlet_constraints = {{0,300.0}, {1,300.0}, {2,300.0}};
    p.initial_temperature = {100.0, 300.0, 300.0, 310.0};
    p.diffusion.neumann_faces.push_back({
        {0,1,2}, [](double, double, double) { return 0.1; }
    });
    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.start_time = 1.0;
    options.end_time = 1.2;
    options.initial_step = 0.1;
    options.max_step = 0.1;
    options.absolute_tolerance = 0.01;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1e-12;
    const auto single = solve_adaptive_heat_3d(p, options);
    options.end_time = 1.1;
    const auto first = solve_adaptive_heat_3d(p, options);
    p.initial_temperature = first.temperature;
    options.start_time = first.final_time;
    options.end_time = 1.2;
    const auto second = solve_adaptive_heat_3d(p, options);
    TOXAL_REQUIRE_NEAR(single.final_time, second.final_time, 1e-14);
    TOXAL_REQUIRE_NEAR(second.temperature[0], 300.0, 1e-13);
    TOXAL_REQUIRE(std::abs(single.temperature[3] - second.temperature[3]) < 0.03);
    for (const auto& d : single.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-9);
    }
    for (const auto& d : second.diagnostics) {
        TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-9);
    }
}

TOXAL_TEST(adaptive_heat_3d_rejects_invalid_controls_and_attempt_limit) {
    auto p = tetra_problem();
    const AdaptiveHeat3DOptions defaults;
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.end_time = o.start_time;
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.max_step = 1e-9;
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.absolute_tolerance = 0;
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.relative_tolerance = -1;
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.initial_step = std::numeric_limits<double>::infinity();
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.max_attempts = 0;
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto o = defaults; o.scheme = static_cast<TransientHeat3DScheme>(100);
        (void)solve_adaptive_heat_3d(p,o);
    }));
    TOXAL_REQUIRE(rejects_invalid([&] {
        auto q = p; q.initial_temperature.pop_back();
        (void)solve_adaptive_heat_3d(q, defaults);
    }));
    AdaptiveHeat3DOptions capped;
    capped.end_time = 0.2;
    capped.initial_step = 0.2;
    capped.max_step = 0.2;
    capped.absolute_tolerance = 1e-8;
    capped.relative_tolerance = 0.0;
    capped.max_attempts = 1U;
    bool capped_failure = false;
    try { (void)solve_adaptive_heat_3d(p, capped); }
    catch (const std::runtime_error&) { capped_failure = true; }
    TOXAL_REQUIRE(capped_failure);
}


TOXAL_TEST(adaptive_heat_3d_observer_emits_projected_initial_and_accepted_fields_only) {
    auto p = tetra_problem();
    p.initial_temperature = {5.0, 6.0, 7.0, 10.0};

    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::BackwardEuler;
    options.start_time = 3.0;
    options.end_time = 3.2;
    options.initial_step = 0.2;
    options.min_step = 1.0e-5;
    options.max_step = 0.2;
    options.absolute_tolerance = 0.002;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;

    std::vector<double> observed_times;
    std::vector<std::vector<double>> observed_fields;
    options.on_step = [&](std::size_t index, double time,
                          const std::vector<double>& temperature) {
        TOXAL_REQUIRE(index == observed_times.size());
        observed_times.push_back(time);
        observed_fields.push_back(temperature);
    };

    const auto result = solve_adaptive_heat_3d(p, options);
    TOXAL_REQUIRE(result.rejected_steps > 0U);
    TOXAL_REQUIRE(observed_times.size() == result.accepted_steps + 1U);
    TOXAL_REQUIRE(observed_fields.size() == observed_times.size());
    TOXAL_REQUIRE_NEAR(observed_times.front(), options.start_time, 1.0e-14);
    TOXAL_REQUIRE_NEAR(observed_fields.front()[0], 0.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(observed_fields.front()[1], 0.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(observed_fields.front()[2], 0.0, 1.0e-14);
    TOXAL_REQUIRE_NEAR(observed_fields.front()[3], 10.0, 1.0e-14);
    for (std::size_t i = 1U; i < observed_times.size(); ++i) {
        TOXAL_REQUIRE(observed_times[i] > observed_times[i - 1U]);
        TOXAL_REQUIRE_NEAR(observed_times[i], result.diagnostics[i - 1U].time, 1.0e-13);
    }
    TOXAL_REQUIRE_NEAR(observed_times.back(), result.final_time, 1.0e-13);
    for (std::size_t i = 0U; i < result.temperature.size(); ++i) {
        TOXAL_REQUIRE_NEAR(observed_fields.back()[i], result.temperature[i], 1.0e-13);
    }
}

TOXAL_TEST(adaptive_heat_3d_observer_exceptions_propagate) {
    auto p = tetra_problem();
    AdaptiveHeat3DOptions options;
    options.on_step = [](std::size_t, double, const std::vector<double>&) {
        throw std::runtime_error("initial observer aborted");
    };
    bool initial_propagated = false;
    try {
        (void)solve_adaptive_heat_3d(p, options);
    } catch (const std::runtime_error& error) {
        initial_propagated = std::string(error.what()) == "initial observer aborted";
    }
    TOXAL_REQUIRE(initial_propagated);

    auto uniform = tetra_problem();
    uniform.diffusion.dirichlet_constraints.clear();
    uniform.diffusion.source = [](double, double, double) { return 2.0; };
    uniform.initial_temperature = {10.0, 10.0, 10.0, 10.0};
    options.start_time = 0.0;
    options.end_time = 0.1;
    options.initial_step = 0.1;
    options.min_step = 0.1;
    options.max_step = 0.1;
    options.absolute_tolerance = 1.0e-8;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;
    options.on_step = [](std::size_t index, double, const std::vector<double>&) {
        if (index == 1U) throw std::runtime_error("accepted observer aborted");
    };
    bool accepted_propagated = false;
    try {
        (void)solve_adaptive_heat_3d(uniform, options);
    } catch (const std::runtime_error& error) {
        accepted_propagated = std::string(error.what()) == "accepted observer aborted";
    }
    TOXAL_REQUIRE(accepted_propagated);
}


TOXAL_TEST(adaptive_heat_3d_reuses_operators_and_ic0_factors_for_repeated_dt) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.diffusion.source = [](double, double, double) { return 1.0; };
    problem.initial_temperature = {1.0, 1.0, 1.0, 1.0};

    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.start_time = 0.0;
    options.end_time = 0.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 1.0e-7;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-12;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto ic0 = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(ic0.accepted_steps == 4U);
    TOXAL_REQUIRE(ic0.rejected_steps == 0U);
    TOXAL_REQUIRE(ic0.full_step_operator_builds == 1U);
    TOXAL_REQUIRE(ic0.half_step_operator_builds == 1U);
    TOXAL_REQUIRE(ic0.full_step_ic0_factor_builds == 1U);
    TOXAL_REQUIRE(ic0.half_step_ic0_factor_builds == 1U);
    TOXAL_REQUIRE_NEAR(ic0.final_time, 0.5, 1.0e-14);
    for (const double temperature : ic0.temperature) {
        TOXAL_REQUIRE_NEAR(temperature, 1.5, 1.0e-10);
    }

    options.release_full_trial_cache = true;
    const auto released = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(released.temperature == ic0.temperature);
    TOXAL_REQUIRE(released.attempts.size() == ic0.attempts.size());
    TOXAL_REQUIRE(released.full_step_operator_builds == released.attempts.size());
    TOXAL_REQUIRE(released.full_step_ic0_factor_builds == released.attempts.size());
    TOXAL_REQUIRE(released.half_step_operator_builds == ic0.half_step_operator_builds);
    TOXAL_REQUIRE(released.half_step_ic0_factor_builds == ic0.half_step_ic0_factor_builds);
    for (std::size_t i = 0; i < ic0.attempts.size(); ++i) {
        TOXAL_REQUIRE(released.attempts[i].normalized_error == ic0.attempts[i].normalized_error);
        TOXAL_REQUIRE(released.attempts[i].accepted == ic0.attempts[i].accepted);
        TOXAL_REQUIRE(released.diagnostics[i].heat_content == ic0.diagnostics[i].heat_content);
        TOXAL_REQUIRE(released.diagnostics[i].balance_residual == ic0.diagnostics[i].balance_residual);
    }
    options.release_half_trial_cache_after_pair = true;
    const auto cold = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(cold.temperature == ic0.temperature);
    TOXAL_REQUIRE(cold.attempts.size() == ic0.attempts.size());
    TOXAL_REQUIRE(cold.full_step_operator_builds == cold.attempts.size());
    TOXAL_REQUIRE(cold.full_step_ic0_factor_builds == cold.attempts.size());
    // A same-operator pair still needs only one build, not two.
    TOXAL_REQUIRE(cold.half_step_operator_builds == cold.attempts.size());
    TOXAL_REQUIRE(cold.half_step_ic0_factor_builds == cold.attempts.size());
    for (std::size_t i = 0; i < ic0.attempts.size(); ++i) {
        TOXAL_REQUIRE(cold.attempts[i].normalized_error == ic0.attempts[i].normalized_error);
        TOXAL_REQUIRE(cold.attempts[i].accepted == ic0.attempts[i].accepted);
        TOXAL_REQUIRE(cold.diagnostics[i].heat_content == ic0.diagnostics[i].heat_content);
        TOXAL_REQUIRE(cold.diagnostics[i].balance_residual == ic0.diagnostics[i].balance_residual);
    }
    options.release_full_trial_cache = false;
    options.release_half_trial_cache_after_pair = false;

    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;
    const auto jacobi = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(jacobi.full_step_operator_builds == 1U);
    TOXAL_REQUIRE(jacobi.half_step_operator_builds == 1U);
    TOXAL_REQUIRE(jacobi.full_step_ic0_factor_builds == 0U);
    TOXAL_REQUIRE(jacobi.half_step_ic0_factor_builds == 0U);
    TOXAL_REQUIRE(jacobi.accepted_steps == ic0.accepted_steps);
    for (std::size_t i = 0; i < ic0.temperature.size(); ++i) {
        TOXAL_REQUIRE_NEAR(ic0.temperature[i], jacobi.temperature[i], 1.0e-11);
    }
}

TOXAL_TEST(adaptive_heat_3d_rebuilds_cached_operators_when_dt_changes) {
    auto problem = tetra_problem();
    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::BackwardEuler;
    options.start_time = 0.0;
    options.end_time = 0.2;
    options.initial_step = 0.2;
    options.min_step = 1.0e-5;
    options.max_step = 0.2;
    options.absolute_tolerance = 0.002;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::IncompleteCholesky0;

    const auto result = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(result.rejected_steps > 0U);
    TOXAL_REQUIRE(result.accepted_steps > 0U);
    TOXAL_REQUIRE(result.full_step_operator_builds > 1U);
    TOXAL_REQUIRE(result.half_step_operator_builds > 1U);
    TOXAL_REQUIRE(result.full_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE(result.half_step_ic0_factor_builds > 1U);
    TOXAL_REQUIRE_NEAR(result.final_time, options.end_time, 1.0e-14);
}


TOXAL_TEST(adaptive_heat_3d_evaluates_static_material_and_load_fields_once_per_study) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.diffusion.cell_diffusivity.clear();
    problem.cell_volumetric_capacity.clear();
    problem.initial_temperature = {1.0, 1.0, 1.0, 1.0};

    std::size_t conductivity_samples = 0U;
    std::size_t capacity_samples = 0U;
    std::size_t source_samples = 0U;
    problem.diffusion.diffusivity =
        [&](double, double, double) {
            ++conductivity_samples;
            return 1.0;
        };
    problem.volumetric_capacity =
        [&](double, double, double) {
            ++capacity_samples;
            return 1.0;
        };
    problem.diffusion.source =
        [&](double, double, double) {
            ++source_samples;
            return 1.0;
        };

    AdaptiveHeat3DOptions options;
    options.scheme = TransientHeat3DScheme::CrankNicolson;
    options.end_time = 0.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 1.0e-7;
    options.relative_tolerance = 0.0;

    const auto result = solve_adaptive_heat_3d(problem, options);
    TOXAL_REQUIRE(result.accepted_steps == 4U);
    TOXAL_REQUIRE(result.rejected_steps == 0U);
    // One tetrahedron has four degree-two volume quadrature points. The
    // spatial callbacks are evaluated once per study, not once per trial.
    TOXAL_REQUIRE(conductivity_samples == 4U);
    TOXAL_REQUIRE(capacity_samples == 4U);
    TOXAL_REQUIRE(source_samples == 4U);
}


TOXAL_TEST(adaptive_heat_3d_time_dependent_dirichlet_face_and_node_use_study_time) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.initial_temperature.assign(4U, 0.0);
    problem.time_dependent_dirichlet_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double time) { return 2.0 * time; }
    });
    problem.time_dependent_dirichlet_constraints.push_back({
        3U, [](double, double, double, double time) { return 2.0 * time; }
    });

    AdaptiveHeat3DOptions options;
    options.start_time = 2.0;
    options.end_time = 2.5;
    options.initial_step = 0.125;
    options.min_step = 0.125;
    options.max_step = 0.125;
    options.absolute_tolerance = 1.0e-7;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_adaptive_heat_3d(problem, options);
        TOXAL_REQUIRE(result.accepted_steps == 4U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        TOXAL_REQUIRE_NEAR(result.final_time, 2.5, 1.0e-14);
        for (const double temperature : result.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 5.0, 1.0e-11);
        }
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          5.0 / 6.0, 1.0e-10);
        double dirichlet_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            dirichlet_energy += diagnostic.dirichlet_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2.0e-9);
        }
        TOXAL_REQUIRE_NEAR(dirichlet_energy, 1.0 / 6.0, 2.0e-10);
    }
}

TOXAL_TEST(adaptive_heat_3d_time_dependent_neumann_uses_full_and_half_time_grids) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.initial_temperature.assign(4U, 0.0);
    problem.time_dependent_neumann_faces.push_back({
        {0U, 1U, 2U},
        [](double, double, double, double time) { return time; }
    });

    AdaptiveHeat3DOptions options;
    options.start_time = 0.0;
    options.end_time = 1.0;
    options.initial_step = 0.25;
    options.min_step = 0.25;
    options.max_step = 0.25;
    options.absolute_tolerance = 1.0e6;
    options.relative_tolerance = 0.0;
    options.solver_options.relative_tolerance = 1.0e-13;
    options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        options.scheme = scheme;
        const auto result = solve_adaptive_heat_3d(problem, options);
        TOXAL_REQUIRE(result.accepted_steps == 4U);
        TOXAL_REQUIRE(result.rejected_steps == 0U);
        const double expected_energy =
            scheme == TransientHeat3DScheme::BackwardEuler ? -0.28125 : -0.25;
        double neumann_energy = 0.0;
        for (const auto& diagnostic : result.diagnostics) {
            neumann_energy += diagnostic.neumann_energy;
            TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 2.0e-9);
        }
        TOXAL_REQUIRE_NEAR(neumann_energy, expected_energy, 2.0e-11);
        TOXAL_REQUIRE_NEAR(result.diagnostics.back().heat_content,
                          expected_energy, 2.0e-9);
    }
}


TOXAL_TEST(adaptive_heat_3d_time_dependent_materials_match_fixed_half_step_history) {
    auto problem = tetra_problem();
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

    AdaptiveHeat3DOptions adaptive_options;
    adaptive_options.scheme = TransientHeat3DScheme::CrankNicolson;
    adaptive_options.start_time = 0.3;
    adaptive_options.end_time = 0.5;
    adaptive_options.initial_step = 0.1;
    adaptive_options.min_step = 0.1;
    adaptive_options.max_step = 0.1;
    adaptive_options.absolute_tolerance = 1.0e6;
    adaptive_options.relative_tolerance = 0.0;
    adaptive_options.solver_options.relative_tolerance = 1.0e-13;
    adaptive_options.solver_options.preconditioner =
        toxal::linalg::PreconditionerType::Jacobi;
    const auto adaptive = solve_adaptive_heat_3d(problem, adaptive_options);
    TOXAL_REQUIRE(adaptive.accepted_steps == 2U);
    TOXAL_REQUIRE(adaptive.rejected_steps == 0U);
    TOXAL_REQUIRE_NEAR(adaptive.final_time, 0.5, 2.0e-14);
    for (const auto& diagnostic : adaptive.diagnostics) {
        TOXAL_REQUIRE_NEAR(diagnostic.balance_residual, 0.0, 3.0e-10);
    }

    TransientHeat3DOptions fixed_options;
    fixed_options.scheme = TransientHeat3DScheme::CrankNicolson;
    fixed_options.start_time = 0.3;
    fixed_options.time_step = 0.05;
    fixed_options.steps = 4U;
    fixed_options.solver_options = adaptive_options.solver_options;
    const auto fixed = solve_transient_heat_3d(problem, fixed_options);
    TOXAL_REQUIRE_NEAR(
        adaptive.temperature[3], fixed.temperature[3], 2.0e-11);
    TOXAL_REQUIRE_NEAR(
        adaptive.diagnostics.back().heat_content,
        fixed.diagnostics.back().heat_content, 2.0e-11);
}


// Compare the real adaptive entry point with an independent closed-form
// semi-discrete solution. For unit-tetra mass M=(I+11^T)/120 and
// stiffness K with all three edges incident on node 0, the eigenpairs
// of (K,M) split into the constant, axial and transverse modes below.
TOXAL_TEST(adaptive_heat_3d_cut_and_timed_loads_match_tetrahedral_modes) {
    constexpr double begin = .25;
    constexpr double end = .75;
    constexpr double strength = 1000.;
    constexpr double cut_total = strength / 6144.;
    constexpr double opposite_moment = strength / 122880.;
    constexpr std::array<double,4> load {
        opposite_moment,cut_total-3.*opposite_moment,opposite_moment,opposite_moment};
    constexpr std::array<double,4> axis {-3.,1.,1.,1.};

    auto p=tetra_problem();
    p.diffusion.dirichlet_constraints.clear();
    p.diffusion.cell_diffusivity.clear();
    p.cell_volumetric_capacity.clear();
    p.initial_temperature={.2,.7,-.4,.3};
    p.nodal_positive_affine_source={-750.,250.,-750.,-750.};
    p.time_dependent_source=[](double,double,double,double t) {return 2.*t*t;};
    p.time_dependent_diffusivity=[](double,double,double,double t) {return 1.+t;};
    p.time_dependent_volumetric_capacity=p.time_dependent_diffusivity;

    // With c(t)=k(t)=1+t, use u=c(t)*T. Then M*u' + K*u = f(t).
    const auto project=[&](const auto& input, std::size_t i, bool axial) {
        const auto mean=std::accumulate(input.begin(), input.end(), 0.)/4.;
        const double coefficient=std::inner_product(input.begin(),input.end(),
                                                    axis.begin(),0.)/12.;
        return axial ? axis[i]*coefficient : input[i]-mean-axis[i]*coefficient;
    };
    const double mean0=std::accumulate(p.initial_temperature.begin(),
                                       p.initial_temperature.end(),0.)*(1.+begin)/4.;
    const auto mean=[&](double t) {
        return mean0+6.*cut_total*(t-begin)+(2./3.)*(t*t*t-begin*begin*begin);
    };
    const auto exact=[&](double t, std::size_t i) {
        double u=mean(t);
        for (bool axial : {false,true}) {
            const double lambda=axial ? 80. : 20.;
            const double z=-lambda*(t-begin);
            u+=std::exp(z)*(1.+begin)*project(p.initial_temperature,i,axial)
                - std::expm1(z)*120.*project(load,i,axial)/lambda;
        }
        return u/(1.+t);
    };

    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                             TransientHeat3DScheme::CrankNicolson}) {
        double prior_error=std::numeric_limits<double>::infinity();
        for (const double tol : {1.e-3,1.e-4,1.e-5}) {
            std::vector<double> published;
            AdaptiveHeat3DOptions opts;
            opts.scheme=scheme;
            opts.start_time=begin;
            opts.end_time=end;
            opts.initial_step=.25;
            opts.max_step=.25;
            opts.absolute_tolerance=tol;
            opts.relative_tolerance=0.;
            opts.solver_options.relative_tolerance=1.e-13;
            double max_field_error=0.;
            opts.on_step=[&](std::size_t i,double t,const auto& field) {
                TOXAL_REQUIRE(i==published.size());
                published.push_back(t);
                for (std::size_t j=0; j<field.size(); ++j)
                    max_field_error=std::max(max_field_error,std::abs(field[j]-exact(t,j)));
            };
            const auto r=solve_adaptive_heat_3d(p,opts);
            TOXAL_REQUIRE(r.rejected_steps>0);
            TOXAL_REQUIRE(r.final_time==end);
            TOXAL_REQUIRE(published.size()==r.accepted_steps+1);
            TOXAL_REQUIRE(r.diagnostics.size()==r.accepted_steps);
            TOXAL_REQUIRE(r.substep_solvers.size()==2*r.accepted_steps);
            double discrete_heat=mean0/6.;
            double largest_closure=0.;
            for (std::size_t i=0; i<r.diagnostics.size(); ++i) {
                const auto& d=r.diagnostics[i];
                const double a=published[i], b=published[i+1], m=(a+b)/2.;
                const double timed=(scheme==TransientHeat3DScheme::CrankNicolson)
                    ? (b-a)*(a*a+2.*m*m+b*b)/12.
                    : (b-a)*(m*m+b*b)/6.;
                const double injected=cut_total*(b-a)+timed;
                discrete_heat+=injected;
                TOXAL_REQUIRE_NEAR(d.time,b,2.e-15);
                TOXAL_REQUIRE_NEAR(d.source_energy,injected,3.e-14);
                TOXAL_REQUIRE_NEAR(d.heat_content,discrete_heat,3.e-12);
                TOXAL_REQUIRE_NEAR(d.balance_residual,0.,2.e-13);
                largest_closure=std::max(largest_closure,std::abs(d.balance_residual));
            }
            TOXAL_REQUIRE(max_field_error < .8 * prior_error);
            prior_error=max_field_error;
            std::ostringstream report;
            report << std::setprecision(12) << "M2_ADAPTIVE_MODES "
                      << (scheme==TransientHeat3DScheme::CrankNicolson ? "CN" : "BE")
                      << " tol=" << tol << " accepted=" << r.accepted_steps
                      << " rejected=" << r.rejected_steps << " max_K=" << max_field_error
                      << " physical_heat_error_J=" << std::abs(discrete_heat-mean(end)/6.)
                      << " max_closure_J=" << largest_closure;
            std::cout << report.str() << '\n';
        }
        TOXAL_REQUIRE(prior_error <
            (scheme==TransientHeat3DScheme::CrankNicolson ? 8.e-5 : 8.e-4));
    }

    // A fixed point quadrature control cannot resolve a cut lying wholly
    // outside its sample points; a small first-law residual is insufficient.
    p.nodal_positive_affine_source.clear();
    p.diffusion.source=[](double x,double,double) {return strength*std::max(x-.75,0.);};
    AdaptiveHeat3DOptions control;
    control.start_time=begin;
    control.end_time=end;
    control.initial_step=.25;
    control.absolute_tolerance=1.e-5;
    control.relative_tolerance=0.;
    const auto unresolved=solve_adaptive_heat_3d(p,control);
    double time=begin;
    double energy_without_cut=0.;
    double observed_energy=0.;
    for (const auto& d : unresolved.diagnostics) {
        const double m=(time+d.time)/2.;
        energy_without_cut+=(d.time-time)*(time*time+2.*m*m+d.time*d.time)/12.;
        observed_energy+=d.source_energy;
        TOXAL_REQUIRE_NEAR(d.balance_residual,0.,2.e-13);
        time=d.time;
    }
    TOXAL_REQUIRE_NEAR(observed_energy,energy_without_cut,2.e-13);
    TOXAL_REQUIRE_NEAR(energy_without_cut+cut_total*(end-begin)-observed_energy,
                      0.08138020833333333,2.e-13);
}

TOXAL_TEST(adaptive_heat_3d_rejects_aggregate_energy_overflow_before_publication) {
    auto p = tetra_problem();
    p.initial_temperature.assign(4U, 0.0);
    p.diffusion.dirichlet_constraints.push_back({3, 0.0});
    // Completely fixed temperatures give exactly zero local error even if
    // heat enters and is removed by the Dirichlet sink. Each linear pulse
    // vanishes at full-step endpoints; CN half steps integrate it exactly.
    p.time_dependent_source = [](double, double, double, double t) {
        return 8e307 * std::max(0.0, 1.0 - std::abs(t - 8.0) / 8.0) +
            1.6e308 * std::max(0.0, 1.0 - std::abs(t - 24.0) / 8.0);
    };
    TransientHeat3DOptions fixed;
    fixed.scheme = TransientHeat3DScheme::CrankNicolson;
    fixed.time_step = 8.0;
    fixed.steps = 4U;
    const auto fine = solve_transient_heat_3d(p, fixed);
    TOXAL_REQUIRE(fine.diagnostics.size() == 4U);
    for (std::size_t i = 0; i < fine.diagnostics.size(); ++i) {
        const auto& d = fine.diagnostics[i];
        const double expected = (i < 2U ? 8e307 : 1.6e308) * (2.0 / 3.0);
        TOXAL_REQUIRE(std::isfinite(d.source_energy));
        TOXAL_REQUIRE_NEAR(d.source_energy / expected, 1.0, 2e-15);
        TOXAL_REQUIRE_NEAR(d.dirichlet_energy / expected, -1.0, 2e-15);
        TOXAL_REQUIRE(d.balance_residual == 0.0);
    }
    AdaptiveHeat3DOptions options;
    options.scheme = fixed.scheme;
    options.initial_step = options.min_step = options.max_step = 16.0;
    options.end_time = 16.0;
    const auto finite = solve_adaptive_heat_3d(p, options);
    TOXAL_REQUIRE(finite.accepted_steps == 1U);
    constexpr double expected = 8e307 * (4.0 / 3.0);
    TOXAL_REQUIRE_NEAR(finite.diagnostics.front().source_energy / expected, 1.0, 2e-15);
    TOXAL_REQUIRE_NEAR(finite.diagnostics.front().dirichlet_energy / expected, -1.0, 2e-15);
    TOXAL_REQUIRE(finite.diagnostics.front().balance_residual == 0.0);

    std::vector<double> callbacks;
    options.end_time = 32.0;
    options.on_step = [&](std::size_t index, double t, const auto& field) {
        TOXAL_REQUIRE(index == callbacks.size());
        TOXAL_REQUIRE(field == p.initial_temperature);
        callbacks.push_back(t);
    };
    bool rejected = false;
    try {
        (void)solve_adaptive_heat_3d(p, options);
    } catch (const std::overflow_error& e) {
        rejected = std::string(e.what()).find("combined source energy") != std::string::npos;
    }
    TOXAL_REQUIRE(rejected);
    TOXAL_REQUIRE((callbacks == std::vector<double>{0.0, 16.0}));
}

TOXAL_TEST(adaptive_heat_3d_uses_actual_substep_widths_at_large_clock_origin) {
    auto problem = tetra_problem();
    problem.diffusion.dirichlet_constraints.clear();
    problem.initial_temperature.assign(4, 0.0);
    const double origin = std::ldexp(1.0, 52);
    problem.time_dependent_source = [=](double, double, double, double t) {
        return t - origin;
    };
    AdaptiveHeat3DOptions options;
    options.start_time = origin;
    options.end_time = origin + 5.0;
    options.initial_step = options.max_step = 5.0;
    options.min_step = 1.0;
    options.absolute_tolerance = 12.0;
    options.relative_tolerance = 0.0;
    std::vector<double> frames;
    options.on_step = [&](std::size_t, double time, const std::vector<double>&) {
        frames.push_back(time);
    };
    for (const auto scheme : {TransientHeat3DScheme::CrankNicolson,
                              TransientHeat3DScheme::BackwardEuler}) {
        options.scheme = scheme;
        frames.clear();
        const auto result = solve_adaptive_heat_3d(problem, options);
        TOXAL_REQUIRE((frames == std::vector<double>{origin, origin + 5.0}));
        TOXAL_REQUIRE(result.accepted_steps == 1U && result.substep_solvers.size() == 2U);
        const bool cn = scheme == TransientHeat3DScheme::CrankNicolson;
        // Actual subintervals are [0, 2] and [2, 5]. CN integrates a linear
        // ramp exactly; BE uses a right rectangle on each of these widths.
        const double expected_temp = cn ? 12.5 : 2.0 * 2.0 + 3.0 * 5.0;
        for (const double temp : result.temperature) {
            TOXAL_REQUIRE_NEAR(temp, expected_temp, 1e-12);
        }
        TOXAL_REQUIRE_NEAR(result.diagnostics.at(0).source_energy, expected_temp / 6.0, 1e-13);
        TOXAL_REQUIRE_NEAR(result.diagnostics.at(0).balance_residual, 0.0, 1e-12);
        if (!cn) {
            // The BE full solution is 25 K. The fine-error multiplier for
            // h1=2, h2=3 is 13/(25-13), not 1 (the equal-step multiplier).
            TOXAL_REQUIRE_NEAR(result.attempts.at(0).normalized_error, 13.0 / 24.0, 1e-12);
        }
    }

    // One tick advances the final time but leaves no intermediate time.
    options.end_time = origin + 1.0;
    frames.clear();
    try {
        (void)solve_adaptive_heat_3d(problem, options);
        TOXAL_REQUIRE(false);
    } catch (const std::runtime_error& error) {
        TOXAL_REQUIRE(std::string(error.what()).find("representable midpoint") != std::string::npos);
    }
    TOXAL_REQUIRE((frames == std::vector<double>{origin}));
}
