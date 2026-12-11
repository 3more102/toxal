#include "test_framework.hpp"

#include "toxal/fem/diffusion_2d.hpp"
#include "toxal/fem/mesh2d.hpp"

#include <stdexcept>
#include <utility>

TOXAL_TEST(mesh2d_rejects_non_manifold_edges) {
    toxal::fem::TriangleMesh2D mesh;
    mesh.nodes = {
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0},
        {0.0, -1.0},
        {0.5, 0.5}
    };
    mesh.elements = {
        {0, 1, 2},
        {1, 0, 3},
        {0, 1, 4}
    };

    bool threw = false;
    try {
        mesh.validate();
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(mesh2d_rejects_duplicate_triangle_with_reversed_connectivity) {
    toxal::fem::TriangleMesh2D mesh;
    mesh.nodes = {
        {0.0, 0.0},
        {1.0, 0.0},
        {0.0, 1.0}
    };
    mesh.elements = {
        {0, 1, 2},
        {2, 1, 0}
    };

    bool threw = false;
    try {
        mesh.validate();
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(diffusion_2d_rejects_duplicate_natural_edge_conditions) {
    auto generated = toxal::fem::make_rectangle_mesh_2d(
        0.0, 1.0, 0.0, 1.0, 1, 1
    );

    toxal::fem::ScalarDiffusion2DProblem problem;
    problem.mesh = std::move(generated.mesh);
    problem.diffusivity = [](const double, const double) { return 1.0; };
    problem.source = [](const double, const double) { return 0.0; };

    for (const std::size_t node : generated.boundary_nodes) {
        problem.dirichlet_constraints.push_back({node, 0.0});
    }

    problem.neumann_conditions.push_back({
        {0, 1},
        [](const double, const double) { return 0.0; }
    });
    problem.robin_conditions.push_back({
        {1, 0},
        [](const double, const double) { return 1.0; },
        [](const double, const double) { return 0.0; }
    });

    bool threw = false;
    try {
        static_cast<void>(toxal::fem::solve_scalar_diffusion_2d(problem));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    TOXAL_REQUIRE(threw);
}

TOXAL_TEST(mesh2d_requires_opposite_sides_of_a_shared_edge_and_referenced_vertices) {
    toxal::fem::TriangleMesh2D mesh{{{0,0}, {1,0}, {0,1}, {0.2,0.5}}, {{0,1,2}, {1,0,3}}};
    for (int i = 0; i < 2; ++i) {
        bool rejected = false;
        try {
            mesh.validate();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        TOXAL_REQUIRE(rejected);
        mesh.elements.resize(1);
    }
}
