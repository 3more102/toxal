#include "test_framework.hpp"
#include "toxal/fem/transient_heat_3d.hpp"

#include <cmath>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
toxal::fem::TransientHeat3DProblem make_streamed_unit_heat() {
    using namespace toxal::fem;
    TransientHeat3DProblem p;
    p.diffusion.mesh = {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    p.diffusion.cell_diffusivity = {1.0};
    p.diffusion.source = [](double,double,double) { return 8.0; };
    p.cell_volumetric_capacity = {4.0};
    p.initial_temperature = {300,300,300,300};
    return p;
}
} // namespace

TOXAL_TEST(transient_heat_3d_streaming_observer_sees_exact_initial_and_every_step) {
    using namespace toxal::fem;
    for (auto scheme : {TransientHeat3DScheme::BackwardEuler,
                        TransientHeat3DScheme::CrankNicolson}) {
        auto p = make_streamed_unit_heat();
        TransientHeat3DOptions options;
        options.scheme = scheme;
        options.time_step = 0.125;
        options.start_time = 2.0;
        options.steps = 4;
        options.retain_step_solutions = false;
        options.solver_options.relative_tolerance = 1e-13;
        options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
        std::size_t seen = 0;
        options.on_step = [&](std::size_t step, double time,
                              const std::vector<double>& field) {
            TOXAL_REQUIRE(step == seen++);
            TOXAL_REQUIRE_NEAR(time, 2.0 + 0.125 * static_cast<double>(step), 1e-14);
            TOXAL_REQUIRE(field.size() == 4U);
            for (double t : field) {
                TOXAL_REQUIRE_NEAR(t, 300.0 + 0.25 * static_cast<double>(step), 1e-9);
            }
        };
        const auto out = solve_transient_heat_3d(p, options);
        TOXAL_REQUIRE(seen == options.steps + 1U);
        TOXAL_REQUIRE_NEAR(out.final_time, 2.5, 1e-14);
        TOXAL_REQUIRE(out.linear_solvers.size() == options.steps);
        TOXAL_REQUIRE(out.diagnostics.size() == options.steps);
        for (const auto& solver : out.linear_solvers) {
            TOXAL_REQUIRE(solver.converged);
            TOXAL_REQUIRE(solver.solution.empty());
        }
        for (double temperature : out.temperature) {
            TOXAL_REQUIRE_NEAR(temperature, 301.0, 1e-9);
        }
        for (const auto& d : out.diagnostics) {
            TOXAL_REQUIRE_NEAR(d.balance_residual, 0.0, 1e-10);
        }
    }
}

TOXAL_TEST(transient_heat_3d_streaming_respects_initial_dirichlet_projection_and_default_history) {
    using namespace toxal::fem;
    auto p = make_streamed_unit_heat();
    p.diffusion.source = [](double,double,double) { return 0.0; };
    p.initial_temperature = {100,10,10,10};
    p.diffusion.dirichlet_constraints = {{0, 0.0}};
    TransientHeat3DOptions options;
    options.steps = 2;
    options.time_step = 0.1;
    options.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    std::vector<std::vector<double>> snapshots;
    options.on_step = [&](std::size_t, double, const std::vector<double>& field) {
        snapshots.push_back(field);
    };
    const auto out = solve_transient_heat_3d(p, options);
    TOXAL_REQUIRE(snapshots.size() == 3U);
    TOXAL_REQUIRE_NEAR(snapshots[0][0], 0.0, 1e-15);
    TOXAL_REQUIRE_NEAR(snapshots[0][1], 10.0, 1e-15);
    TOXAL_REQUIRE(out.linear_solvers.size() == 2U);
    TOXAL_REQUIRE(out.linear_solvers[0].solution.size() == 4U);
    TOXAL_REQUIRE(out.linear_solvers[1].solution.size() == 4U);
    for (std::size_t i = 0; i < 4U; ++i) {
        TOXAL_REQUIRE_NEAR(snapshots[1][i], out.linear_solvers[0].solution[i], 1e-13);
        TOXAL_REQUIRE_NEAR(snapshots[2][i], out.temperature[i], 1e-13);
        TOXAL_REQUIRE_NEAR(snapshots[2][i], out.linear_solvers[1].solution[i], 1e-13);
    }
}

TOXAL_TEST(transient_heat_3d_streaming_callback_exceptions_propagate) {
    using namespace toxal::fem;
    auto p = make_streamed_unit_heat();
    TransientHeat3DOptions options;
    options.steps = 2;
    bool initial_threw = false;
    options.on_step = [](std::size_t, double, const std::vector<double>&) {
        throw std::runtime_error("initial observer exception");
    };
    try {
        (void)solve_transient_heat_3d(p, options);
    } catch (const std::runtime_error& err) {
        initial_threw = std::string(err.what()) == "initial observer exception";
    }
    TOXAL_REQUIRE(initial_threw);

    bool step_threw = false;
    options.on_step = [](std::size_t step, double, const std::vector<double>&) {
        if (step == 1U) throw std::runtime_error("step observer exception");
    };
    try {
        (void)solve_transient_heat_3d(p, options);
    } catch (const std::runtime_error& err) {
        step_threw = std::string(err.what()) == "step observer exception";
    }
    TOXAL_REQUIRE(step_threw);

    std::size_t calls = 0;
    options.time_step = -1.0;
    options.on_step = [&](std::size_t, double, const std::vector<double>&) {
        ++calls;
    };
    try {
        (void)solve_transient_heat_3d(p, options);
    } catch (const std::invalid_argument&) {}
    TOXAL_REQUIRE(calls == 0U);
}


TOXAL_TEST(transient_heat_3d_rejects_time_steps_that_do_not_advance_physical_time) {
    using namespace toxal::fem;
    auto p = make_streamed_unit_heat();
    TransientHeat3DOptions options;
    options.start_time = 1.0;
    options.time_step = 0.5 * std::numeric_limits<double>::epsilon();
    options.steps = 2;
    std::size_t callbacks = 0;
    options.on_step = [&](std::size_t, double, const std::vector<double>&) {
        ++callbacks;
    };

    bool rejected = false;
    try {
        (void)solve_transient_heat_3d(p, options);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
    TOXAL_REQUIRE(callbacks == 0U);
}

TOXAL_TEST(transient_heat_3d_balance_limit_rejects_before_publishing_bad_step) {
    using namespace toxal::fem;
    auto problem=make_streamed_unit_heat();
    problem.initial_temperature.assign(4,0.0);
    problem.diffusion.source={};
    problem.time_dependent_source=[](double,double,double,double t) {
        return t > .25 ? 48.0 : 0.0;
    };
    TransientHeat3DOptions options;
    options.steps=3;
    options.time_step=.25;
    options.solver_options.absolute_tolerance=1000.0; // Deliberately accept the zero increment.
    const auto unguarded=solve_transient_heat_3d(problem,options);
    TOXAL_REQUIRE(unguarded.linear_solvers[1].converged);
    TOXAL_REQUIRE_NEAR(unguarded.diagnostics[0].balance_residual,0.0,0.0);
    TOXAL_REQUIRE_NEAR(unguarded.diagnostics[1].balance_residual,-2.0,1e-14);

    for (bool retain : {false,true}) {
        options.retain_step_solutions=retain;
        std::vector<std::size_t> steps, accepted;
        options.on_step=[&](std::size_t step,double,const auto&) {steps.push_back(step);};
        options.on_accepted_step=[&](std::size_t step,const auto&,const auto& d,const auto& cg) {
            TOXAL_REQUIRE(cg.converged && d.balance_residual==0.);
            accepted.push_back(step);
        };
        bool caught=false;
        try {
            (void)solve_transient_heat_3d_with_balance_limit(problem,1.0,options);
        } catch (const TransientHeat3DBalanceLimitExceeded& e) {
            caught=true;
            TOXAL_REQUIRE(e.step()==2);
            TOXAL_REQUIRE(e.time()==.5);
            TOXAL_REQUIRE(e.limit_joules()==1.0);
            TOXAL_REQUIRE(e.residual_joules()==unguarded.diagnostics[1].balance_residual);
        }
        TOXAL_REQUIRE(caught);
        const std::vector<std::size_t> prefix{0,1};
        TOXAL_REQUIRE(steps==prefix);
        TOXAL_REQUIRE((accepted==std::vector<std::size_t>{1}));
    }
}

TOXAL_TEST(transient_heat_3d_balance_limit_accepts_equal_threshold_and_uses_unchanged_solution) {
    using namespace toxal::fem;
    const auto problem=make_streamed_unit_heat();
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        TransientHeat3DOptions options;
        options.scheme=scheme;
        options.steps=1;
        const auto original=solve_transient_heat_3d(problem,options);
        const double limit=std::abs(original.diagnostics[0].balance_residual);
        const auto checked=solve_transient_heat_3d_with_balance_limit(problem,limit,options);
        TOXAL_REQUIRE(checked.temperature==original.temperature);
        TOXAL_REQUIRE(checked.linear_solvers[0].iterations==original.linear_solvers[0].iterations);
        TOXAL_REQUIRE(checked.diagnostics[0].balance_residual==
                     original.diagnostics[0].balance_residual);
    }
}

TOXAL_TEST(transient_heat_3d_invalid_balance_limit_rejects_before_user_callbacks) {
    using namespace toxal::fem;
    auto problem=make_streamed_unit_heat();
    std::size_t calls=0;
    problem.diffusion.source=[&](double,double,double) {++calls; return 0.0;};
    TransientHeat3DOptions options;
    options.on_step=[&](std::size_t,double,const auto&) {++calls;};
    for (const double limit : {-1.0, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()}) {
        bool caught=false;
        try {
            (void)solve_transient_heat_3d_with_balance_limit(problem,limit,options);
        } catch (const std::invalid_argument&) {
            caught=true;
        }
        TOXAL_REQUIRE(caught);
    }
    TOXAL_REQUIRE(calls==0);
}

TOXAL_TEST(transient_heat_3d_conservative_cn_combines_all_weighted_loads) {
    using namespace toxal::fem;
    constexpr double dt=.125;
    const auto exact=[](double x,double y,double t) {
        return 10+t+(2+3*t)*x+(1+2*t)*y;
    };
    auto box=make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(box.mesh);
    p.diffusion.cell_diffusivity.assign(p.diffusion.mesh.elements.size(),2.0);
    p.time_dependent_volumetric_capacity=[](double,double,double,double t) {return 3+t;};
    p.time_dependent_source=[&](double x,double y,double,double t) {
        return exact(x,y,t)+(3+t)*(1+3*x+2*y);
    };
    for (const auto& point : p.diffusion.mesh.nodes) {
        p.initial_temperature.push_back(exact(point.x,point.y,0));
    }
    for (const auto& face : box.boundary_faces) {
        const auto on=[&](bool x_axis,double coordinate) {
            return std::ranges::all_of(face,[&](std::size_t node) {
                const auto& point=p.diffusion.mesh.nodes[node];
                return (x_axis ? point.x : point.y)==coordinate;
            });
        };
        if (on(true,0)) {
            p.time_dependent_dirichlet_faces.push_back({face,
                [&](double x,double y,double,double t) {return exact(x,y,t);}});
        } else if (on(true,1)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double t){return 5+t;},
                [&](double x,double y,double,double t) {
                    return exact(x,y,t)+2*(2+3*t)/(5+t);
                }});
        } else if (on(false,0) || on(false,1)) {
            const double sign=on(false,0) ? 1.0 : -1.0;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double,double,double,double t) {return sign*2*(1+2*t);}});
        }
    }
    TransientHeat3DOptions options;
    options.scheme=TransientHeat3DScheme::CrankNicolson;
    options.steps=3;
    options.time_step=dt;
    options.solver_options.relative_tolerance=1e-13;
    options.solver_options.absolute_tolerance=1e-14;
    options.retain_step_solutions=false;
    std::size_t callbacks=0;
    options.on_step=[&](std::size_t step,double time,const auto& u) {
        TOXAL_REQUIRE(step==callbacks++);
        TOXAL_REQUIRE(time==static_cast<double>(step)*dt);
        for (std::size_t i=0;i<u.size();++i) {
            const auto& node=p.diffusion.mesh.nodes[i];
            TOXAL_REQUIRE_NEAR(u[i],exact(node.x,node.y,time),1e-10);
        }
    };
    const auto out=solve_transient_heat_3d_with_balance_limit(p,1e-10,options);
    TOXAL_REQUIRE(callbacks==4);
    for (const auto& d : out.diagnostics) {
        const double mid=d.time-.5*dt;
        const double exchange=dt*2*(2+3*mid);
        TOXAL_REQUIRE_NEAR(d.heat_content,(3+d.time)*exact(.5,.5,d.time),1e-10);
        TOXAL_REQUIRE_NEAR(d.source_energy,dt*(exact(.5,.5,mid)+(3+mid)*3.5),1e-10);
        TOXAL_REQUIRE_NEAR(d.neumann_energy,0.0,1e-10);
        TOXAL_REQUIRE_NEAR(d.robin_energy,exchange,1e-10);
        TOXAL_REQUIRE_NEAR(d.dirichlet_energy,-exchange,1e-10);
    }
}
