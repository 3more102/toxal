#include "test_framework.hpp"
#include "toxal/physics/electrothermal_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {
using namespace toxal::fem;
using namespace toxal::physics;

bool at_x(const TetrahedralMesh3D& mesh, const BoundaryFace3D& face, double x) {
    return std::all_of(face.begin(), face.end(),
        [&](std::size_t i) { return mesh.nodes[i].x == x; });
}

Electrothermal3DProblem make_plate(double left_v, double right_v) {
    const auto box = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 2, 2, 2);
    Electrothermal3DProblem p;
    p.electrical.mesh = box.mesh;
    p.thermal.mesh = box.mesh;
    p.electrical.cell_diffusivity.assign(box.mesh.elements.size(), 2.0);
    p.thermal.cell_diffusivity.assign(box.mesh.elements.size(), 4.0);
    for (const auto& f : box.boundary_faces) {
        if (at_x(box.mesh, f, 0.0)) {
            p.electrical.dirichlet_faces.push_back({
                f, [left_v](double, double, double) { return left_v; }
            });
            p.thermal.dirichlet_faces.push_back({
                f, [](double, double, double) { return 300.0; }
            });
        } else if (at_x(box.mesh, f, 1.0)) {
            p.electrical.dirichlet_faces.push_back({
                f, [right_v](double, double, double) { return right_v; }
            });
            p.thermal.dirichlet_faces.push_back({
                f, [](double, double, double) { return 300.0; }
            });
        }
    }
    return p;
}
template<class F> bool rejects(F&& f) {
    try { f(); } catch (const std::exception&) { return true; }
    return false;
}
} // namespace

TOXAL_TEST(electrothermal_3d_dc_parallel_plate_and_thermal_power_conservation) {
    const auto p = make_plate(0.0, 10.0);
    const auto r = solve_one_way_electrothermal_3d(p);
    TOXAL_REQUIRE(r.electrical_solution.linear_solver.converged);
    TOXAL_REQUIRE(r.thermal_solution.linear_solver.converged);
    TOXAL_REQUIRE(r.joule_density.size() == p.electrical.mesh.elements.size());
    TOXAL_REQUIRE_NEAR(r.total_joule_power_watts, 200.0, 1e-7);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.generated_heat, 200.0, 1e-7);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.signed_balance_defect, 0.0, 2e-7);
    TOXAL_REQUIRE(r.thermal_balance.max_free_equation_residual < 2e-7);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.constraint_outward_heat, 200.0, 2e-7);
    for (std::size_t i = 0; i < r.joule_density.size(); ++i) {
        TOXAL_REQUIRE_NEAR(r.electric_field[i].x, -10.0, 1e-8);
        TOXAL_REQUIRE_NEAR(r.current_density[i].x, -20.0, 1e-8);
        TOXAL_REQUIRE_NEAR(r.current_density[i].y, 0.0, 1e-8);
        TOXAL_REQUIRE_NEAR(r.joule_density[i], 200.0, 1e-7);
    }
    for (std::size_t i = 0; i < p.electrical.mesh.nodes.size(); ++i) {
        const double x = p.electrical.mesh.nodes[i].x;
        TOXAL_REQUIRE_NEAR(r.electrical_solution.values[i], 10.0*x, 1e-8);
        if (x == 0.0 || x == 1.0) {
            TOXAL_REQUIRE_NEAR(r.thermal_solution.values[i], 300.0, 1e-8);
        }
        if (x == 0.5) {
            TOXAL_REQUIRE_NEAR(r.thermal_solution.values[i], 306.25, 0.5);
        }
    }
    TOXAL_REQUIRE(p.thermal.cell_source.empty());
}

TOXAL_TEST(electrothermal_3d_spd_tensor_gauge_invariance_and_joule_density) {
    const auto box = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 1, 1, 1);
    auto make = [&](double shift) {
        Electrothermal3DProblem p;
        p.electrical.mesh = box.mesh;
        p.thermal.mesh = box.mesh;
        p.electrical.cell_diffusivity_tensors.assign(
            box.mesh.elements.size(), {2, 3, 4, 0.25, 0, 0});
        p.thermal.cell_diffusivity.assign(box.mesh.elements.size(), 3.0);
        for (const auto& face : box.boundary_faces) {
            p.electrical.dirichlet_faces.push_back({
                face, [shift](double x, double, double) { return x + shift; }
            });
            p.thermal.dirichlet_faces.push_back({
                face, [](double, double, double) { return 300.0; }
            });
        }
        return p;
    };
    const auto a = solve_one_way_electrothermal_3d(make(0));
    const auto b = solve_one_way_electrothermal_3d(make(4));
    TOXAL_REQUIRE_NEAR(a.total_joule_power_watts, 2.0, 1e-10);
    TOXAL_REQUIRE_NEAR(b.total_joule_power_watts, 2.0, 1e-10);
    TOXAL_REQUIRE_NEAR(a.thermal_balance.generated_heat, 2.0, 1e-10);
    TOXAL_REQUIRE_NEAR(a.thermal_balance.constraint_outward_heat, 2.0, 1e-9);
    for (std::size_t i = 0; i < a.joule_density.size(); ++i) {
        TOXAL_REQUIRE_NEAR(a.joule_density[i], 2.0, 1e-10);
        TOXAL_REQUIRE_NEAR(a.current_density[i].x, -2.0, 1e-10);
        TOXAL_REQUIRE_NEAR(a.current_density[i].y, -0.25, 1e-10);
        TOXAL_REQUIRE_NEAR(a.joule_density[i], b.joule_density[i], 1e-10);
    }
}

TOXAL_TEST(electrothermal_3d_additive_base_heat_sources_and_zero_voltage_gradient) {
    auto p = make_plate(5.0, 5.0);
    p.thermal.cell_source.assign(p.thermal.mesh.elements.size(), 7.0);
    p.thermal.source = [](double, double, double) { return 3.0; };
    const auto r = solve_one_way_electrothermal_3d(p);
    TOXAL_REQUIRE_NEAR(r.total_joule_power_watts, 0.0, 1e-11);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.generated_heat, 10.0, 1e-9);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.constraint_outward_heat, 10.0, 1e-7);
    for (double q : r.joule_density) TOXAL_REQUIRE_NEAR(q, 0.0, 1e-11);
    for (double q : r.heated_thermal_problem.cell_source)
        TOXAL_REQUIRE_NEAR(q, 7.0, 1e-11);
    for (double q : p.thermal.cell_source) TOXAL_REQUIRE_NEAR(q, 7.0, 1e-11);
}

TOXAL_TEST(electrothermal_3d_rejects_misaligned_mesh_and_invalid_materials) {
    auto p = make_plate(0.0, 1.0);
    p.thermal.mesh.nodes.front().x += 0.001;
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p); }));
    p = make_plate(0.0, 1.0);
    std::swap(p.thermal.mesh.elements[0], p.thermal.mesh.elements[1]);
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p); }));
    p = make_plate(0.0, 1.0);
    p.electrical.cell_diffusivity.front() = -1.0;
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p); }));
    p = make_plate(0.0, 1.0);
    p.thermal.cell_source = {1.0};
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p); }));
    p = make_plate(0.0, 1.0);
    p.thermal.cell_source.assign(
        p.thermal.mesh.elements.size(), std::numeric_limits<double>::infinity());
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p); }));
}

namespace {
void reverse_thermal_mesh(ScalarDiffusion3DProblem& p) {
    const auto count = p.mesh.nodes.size();
    std::reverse(p.mesh.nodes.begin(), p.mesh.nodes.end());
    for (auto& c : p.dirichlet_constraints) c.node = count - 1 - c.node;
    for (auto& b : p.dirichlet_faces)
        for (auto& n : b.face) n = count - 1 - n;
    for (auto& b : p.neumann_faces)
        for (auto& n : b.face) n = count - 1 - n;
    for (auto& b : p.robin_faces)
        for (auto& n : b.face) n = count - 1 - n;
    for (auto& e : p.mesh.elements) {
        for (auto& n : e) n = count - 1 - n;
        std::swap(e[0], e[1]);
    }
    std::reverse(p.mesh.elements.begin(), p.mesh.elements.end());
    std::reverse(p.cell_diffusivity.begin(), p.cell_diffusivity.end());
    std::reverse(p.cell_diffusivity_tensors.begin(), p.cell_diffusivity_tensors.end());
    std::reverse(p.cell_source.begin(), p.cell_source.end());
}
}

TOXAL_TEST(electrothermal_3d_reordered_opt_in_conservative_heterogeneous_transfer) {
    auto p = make_plate(0, 8);
    for (std::size_t i=0; i<p.electrical.mesh.elements.size(); ++i) {
        if (p.electrical.mesh.nodes[p.electrical.mesh.elements[i][0]].x < .5)
            p.electrical.cell_diffusivity[i] = 8;
    }
    p.thermal.cell_source.resize(p.thermal.mesh.elements.size());
    for (std::size_t i=0; i<p.thermal.cell_source.size(); ++i) {
        p.thermal.cell_source[i] = 1.0 + i * .1;
        p.thermal.cell_diffusivity[i] = 3.0 + i * .05;
    }
    const auto a = solve_one_way_electrothermal_3d(p);
    reverse_thermal_mesh(p.thermal);
    auto b = solve_one_way_electrothermal_3d(p, {}, {}, ElectrothermalMeshMatch3D::ExactReordered);
    TOXAL_REQUIRE(a.total_joule_power_watts == b.total_joule_power_watts);
    TOXAL_REQUIRE(b.thermal_to_electrical_cell.size() == b.joule_density.size());
    for (std::size_t i=0; i<b.joule_density.size(); ++i) {
        auto j = b.joule_density.size()-1-i;
        TOXAL_REQUIRE(b.thermal_to_electrical_cell[i] == j);
        TOXAL_REQUIRE(a.thermal_to_electrical_cell[j] == j);
        TOXAL_REQUIRE_NEAR(b.heated_thermal_problem.cell_source[i],
            p.thermal.cell_source[i]+b.joule_density[j], 1e-12);
    }
    for (std::size_t i=0; i<b.thermal_solution.values.size(); ++i)
        TOXAL_REQUIRE_NEAR(b.thermal_solution.values[i],
            a.thermal_solution.values[b.thermal_solution.values.size()-1-i], 1e-7);
    TOXAL_REQUIRE_NEAR(b.thermal_balance.generated_heat, a.thermal_balance.generated_heat, 1e-9);
    TOXAL_REQUIRE_NEAR(b.thermal_balance.signed_balance_defect, 0, 1e-7);
}

TOXAL_TEST(electrothermal_3d_reordered_rejects_different_geometry_before_callbacks) {
    auto p = make_plate(0,1);
    p.thermal.mesh.nodes[0].x -= .01;
    int calls=0;
    p.electrical.diffusivity=[&](double,double,double){++calls;return 1.;};
    p.electrical.cell_diffusivity.clear();
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p, {}, {}, ElectrothermalMeshMatch3D::ExactReordered); }));
    TOXAL_REQUIRE(calls == 0);
}

TOXAL_TEST(electrothermal_3d_reordered_opt_in_zero_gradient_no_joule_heat) {
    auto p=make_plate(0,0);
    reverse_thermal_mesh(p.thermal);
    p.thermal.cell_source.assign(p.thermal.mesh.elements.size(),2);
    auto r=solve_one_way_electrothermal_3d(p, {}, {}, ElectrothermalMeshMatch3D::ExactReordered);
    TOXAL_REQUIRE(r.total_joule_power_watts == 0);
    TOXAL_REQUIRE_NEAR(r.thermal_balance.generated_heat,2,1e-10);
    TOXAL_REQUIRE(std::all_of(r.joule_density.begin(),r.joule_density.end(),[](double v){return v==0.;}));
}

TOXAL_TEST(electrothermal_3d_reordered_rejects_nonbijective_coincident_nodes) {
    auto p=make_plate(0,1);
    p.thermal.mesh.nodes[0]=p.thermal.mesh.nodes[1];
    TOXAL_REQUIRE(rejects([&] { (void)solve_one_way_electrothermal_3d(p, {}, {}, ElectrothermalMeshMatch3D::ExactReordered); }));
}

TOXAL_TEST(electrothermal_3d_reordered_refuses_same_vertices_different_tetrahedra) {
    auto p=make_plate(0,1);
    // Reflecting the box mesh through x=0.5 retains the identical geometric
    // coordinate set but changes the body-diagonal triangulation.
    for(auto& n:p.thermal.mesh.nodes)n.x=1-n.x;
    p.thermal.mesh.validate();
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_one_way_electrothermal_3d(p, {}, {}, ElectrothermalMeshMatch3D::ExactReordered);
    }));
}

TOXAL_TEST(electrothermal_3d_reordered_rejects_unknown_mode_before_solving) {
    auto p=make_plate(0,1);
    TOXAL_REQUIRE(rejects([&] {
        (void)solve_one_way_electrothermal_3d(p, {}, {}, static_cast<ElectrothermalMeshMatch3D>(17));
    }));
}
