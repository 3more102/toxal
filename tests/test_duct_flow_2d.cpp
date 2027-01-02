#include "test_framework.hpp"

#include "toxal/fem/h1_space_2d.hpp"
#include "toxal/physics/duct_flow_2d.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace {
using toxal::fem::H1TriangleOrder;
using toxal::physics::DuctFlow2DProblem;
using toxal::physics::solve_duct_flow_2d;

DuctFlow2DProblem square(std::size_t n) {
    return {toxal::fem::make_rectangle_mesh_2d(0, 1, 0, 1, n, n).mesh, 1., 1.};
}

template<class Exception, class F>
void expect_failure(F run) {
    try {
        run();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error("Expected duct flow failure.");
}
} // namespace

TOXAL_TEST(duct_flow_p1_hand_assembly_and_reversed_cells) {
    auto problem = square(2);
    problem.order = H1TriangleOrder::P1;
    problem.dynamic_viscosity_pa_s = 2.;
    problem.pressure_drop_pa_per_m = 8.;
    for (auto& t : problem.cross_section.elements) {
        std::swap(t[0], t[1]);
    }
    const auto result = solve_duct_flow_2d(problem);
    // Single interior hat function. Integral = 1/4, stiffness = 4 * mu.
    TOXAL_REQUIRE_NEAR(result.linear_solver.solution.at(4), 0.25, 1.e-13);
    TOXAL_REQUIRE_NEAR(result.flow_rate_m3_per_s, 0.0625, 1.e-13);
    TOXAL_REQUIRE_NEAR(result.viscous_dissipation_w_per_m, 0.5, 1.e-13);
}

TOXAL_TEST(duct_flow_quadratic_square_rate_and_boundary) {
    const auto grid = toxal::fem::make_rectangle_mesh_2d(0, 1, 0, 1, 12, 12);
    const DuctFlow2DProblem problem{grid.mesh, 1., 1.};
    const auto result = solve_duct_flow_2d(problem);
    TOXAL_REQUIRE_NEAR(result.area_m2, 1., 1.e-14);
    // Odd-mode series for a square. Derivation in verification/duct_flow_2d.
    TOXAL_REQUIRE_NEAR(result.flow_rate_m3_per_s, 0.03514425373879, 3.e-6);
    TOXAL_REQUIRE_NEAR(result.viscous_dissipation_w_per_m, result.pressure_work_w_per_m, 1.e-11);
    const toxal::fem::H1DofManager2D space(grid.mesh, problem.order);
    const auto& u = result.linear_solver.solution;
    TOXAL_REQUIRE(u.size() == space.dof_count());
    for (const auto& edge : grid.boundary_edges) {
        TOXAL_REQUIRE(u.at(edge[0]) == 0.);
        TOXAL_REQUIRE(u.at(space.edge_dof(edge[0], edge[1]).value()) == 0.);
    }
}

TOXAL_TEST(duct_flow_reverse_pressure_viscosity_scaling_and_rest) {
    auto problem = square(5);
    const auto forward = solve_duct_flow_2d(problem);
    problem.pressure_drop_pa_per_m = -3.;
    problem.dynamic_viscosity_pa_s = 2.;
    const auto reverse = solve_duct_flow_2d(problem);
    TOXAL_REQUIRE_NEAR(reverse.mean_velocity_m_per_s, -1.5 * forward.mean_velocity_m_per_s, 1.e-11);
    TOXAL_REQUIRE_NEAR(reverse.viscous_dissipation_w_per_m, 4.5 * forward.pressure_work_w_per_m, 1.e-11);
    problem.pressure_drop_pa_per_m = 0.;
    const auto rest = solve_duct_flow_2d(problem);
    TOXAL_REQUIRE(rest.flow_rate_m3_per_s == 0. && rest.viscous_dissipation_w_per_m == 0.);
}

TOXAL_TEST(duct_flow_rejects_invalid_material_drive_and_order) {
    auto problem = square(3);
    auto invalid = [&] { static_cast<void>(solve_duct_flow_2d(problem)); };
    for (const double mu : {0., -1., std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity()}) {
        problem.dynamic_viscosity_pa_s = mu;
        expect_failure<std::invalid_argument>(invalid);
    }
    problem.dynamic_viscosity_pa_s = 1.;
    problem.pressure_drop_pa_per_m = std::numeric_limits<double>::infinity();
    expect_failure<std::invalid_argument>(invalid);
    problem.pressure_drop_pa_per_m = 1.;
    problem.order = static_cast<H1TriangleOrder>(5);
    expect_failure<std::invalid_argument>(invalid);
}

TOXAL_TEST(duct_flow_no_false_success_for_all_wall_nodes_or_cg_failure) {
    auto coarse = square(1);
    coarse.order = H1TriangleOrder::P1;
    expect_failure<std::runtime_error>([&] { static_cast<void>(solve_duct_flow_2d(coarse)); });
    toxal::linalg::SolverOptions options;
    options.max_iterations = 1;
    expect_failure<std::runtime_error>([&] { static_cast<void>(solve_duct_flow_2d(square(7), options)); });
}

TOXAL_TEST(duct_flow_rejects_disconnected_unresolved_channel) {
    auto problem = square(3);
    auto& mesh = problem.cross_section;
    const auto first = mesh.nodes.size();
    mesh.nodes.insert(mesh.nodes.end(), {{2., 0.}, {3., 0.}, {2., 1.}});
    mesh.elements.push_back({first, first + 1, first + 2});
    expect_failure<std::invalid_argument>([&] { static_cast<void>(solve_duct_flow_2d(problem)); });
}

TOXAL_TEST(duct_flow_identifies_interior_no_slip_obstacle) {
    auto problem = square(3);
    auto& mesh = problem.cross_section;
    // Remove the centre pair of triangles in a 3 by 3 square mesh.
    mesh.elements.erase(mesh.elements.begin() + 8, mesh.elements.begin() + 10);
    const auto result = solve_duct_flow_2d(problem);
    TOXAL_REQUIRE_NEAR(result.area_m2, 8. / 9., 1.e-14);
    const toxal::fem::H1DofManager2D space(mesh, problem.order);
    const auto& u = result.linear_solver.solution;
    TOXAL_REQUIRE(u.at(5) == 0. && u.at(space.edge_dof(5, 6).value()) == 0.);
    TOXAL_REQUIRE(result.flow_rate_m3_per_s > 0.);
}

TOXAL_TEST(duct_rate_hand_assembly_and_unbalanced_wall_stress) {
    auto grid = square(2);
    for (std::size_t e = 0; e < grid.cross_section.elements.size(); e += 2) {
        auto& t = grid.cross_section.elements[e];
        std::swap(t[0], t[1]);
    }
    const toxal::physics::DuctRateModel2D model(grid.cross_section, 2., H1TriangleOrder::P1);
    // As in the forward test, one free hat. On four of the eight wall
    // edges the adjacent triangle is at rest. The others have du/dn = -1/2.
    const auto r = model.at_flow_rate(.0625);
    TOXAL_REQUIRE_NEAR(r.pressure_drop_pa_per_m, 8., 1.e-13);
    TOXAL_REQUIRE_NEAR(r.velocity_m_per_s.at(4), .25, 1.e-13);
    TOXAL_REQUIRE_NEAR(r.mean_velocity_m_per_s, .0625, 1.e-13);
    TOXAL_REQUIRE_NEAR(r.pressure_work_w_per_m, .5, 1.e-13);
    TOXAL_REQUIRE_NEAR(r.viscous_dissipation_w_per_m, .5, 1.e-13);
    TOXAL_REQUIRE(r.walls.size() == 8);
    for (const auto& w : r.walls) {
        TOXAL_REQUIRE_NEAR(w.length_m, .5, 1.e-14);
        TOXAL_REQUIRE(w.shear_pa == 0. || std::abs(w.shear_pa - 1.) < 1.e-13);
    }
    TOXAL_REQUIRE_NEAR(r.wall_drag_n_per_m, 2., 1.e-13);
    TOXAL_REQUIRE_NEAR(r.momentum_defect_n_per_m, 6., 1.e-13);
}

TOXAL_TEST(duct_rate_quadratic_hole_orientation_and_reuse) {
    auto grid = square(6);
    auto& mesh = grid.cross_section;
    mesh.elements.erase(mesh.elements.begin() + 28, mesh.elements.begin() + 30);
    const toxal::physics::DuctRateModel2D model(mesh, 1.);
    const auto positive = model.at_flow_rate(.02);
    for (auto& t : mesh.elements) std::swap(t[1], t[2]);
    const auto negative = toxal::physics::DuctRateModel2D(mesh, 1.).at_flow_rate(-.04);
    grid.pressure_drop_pa_per_m = negative.pressure_drop_pa_per_m;
    const auto forward = solve_duct_flow_2d(grid);
    TOXAL_REQUIRE_NEAR(forward.flow_rate_m3_per_s, -.04, 1.e-11);
    TOXAL_REQUIRE_NEAR(negative.pressure_work_w_per_m, 4. * positive.pressure_work_w_per_m, 1.e-11);
    TOXAL_REQUIRE_NEAR(negative.viscous_dissipation_w_per_m, forward.viscous_dissipation_w_per_m, 1.e-11);
    for (std::size_t i = 0; i < negative.velocity_m_per_s.size(); ++i) {
        TOXAL_REQUIRE_NEAR(negative.velocity_m_per_s[i], forward.linear_solver.solution.at(i), 1.e-10);
    }
    TOXAL_REQUIRE(positive.walls.size() == 28 && negative.walls.size() == 28);
    double inner_drag = 0.;
    for (std::size_t i = 0; i < positive.walls.size(); ++i) {
        const auto& edge = positive.walls[i].edge;
        TOXAL_REQUIRE(edge == negative.walls[i].edge);
        TOXAL_REQUIRE_NEAR(negative.walls[i].shear_pa, -2. * positive.walls[i].shear_pa, 1.e-10);
        if (edge[0] == 16 || edge[0] == 17 || edge[0] == 23) inner_drag += positive.walls[i].shear_pa;
    }
    TOXAL_REQUIRE(inner_drag > 0.);
    const auto zero = model.at_flow_rate(0.);
    TOXAL_REQUIRE(zero.pressure_drop_pa_per_m == 0. && zero.wall_drag_n_per_m == 0.);
    for (double u : zero.velocity_m_per_s) TOXAL_REQUIRE(u == 0.);
    TOXAL_REQUIRE(model.at_flow_rate(.02).velocity_m_per_s == positive.velocity_m_per_s);
}

TOXAL_TEST(duct_rate_rejects_nonfinite_unrepresentable_and_unresolved) {
    const auto grid = square(1);
    expect_failure<std::runtime_error>([&] {
        const toxal::physics::DuctRateModel2D model(grid.cross_section, 1., H1TriangleOrder::P1);
    });
    const toxal::physics::DuctRateModel2D model(grid.cross_section, 1.);
    using Limits = std::numeric_limits<double>;
    for (const double rate : {Limits::quiet_NaN(), Limits::infinity(), -Limits::infinity()}) {
        expect_failure<std::invalid_argument>([&] { static_cast<void>(model.at_flow_rate(rate)); });
    }
    for (const double rate : {Limits::max(), Limits::min()}) {
        expect_failure<std::overflow_error>([&] { static_cast<void>(model.at_flow_rate(rate)); });
    }
}
