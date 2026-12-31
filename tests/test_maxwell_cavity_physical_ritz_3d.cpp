#include "test_framework.hpp"
#include "toxal/physics/maxwell_cavity_sparse_3d.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

using namespace toxal::physics;

TOXAL_TEST(maxwell_sparse_physical_ritz_remains_accurate_when_shift_dominates_spectrum) {
    const auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,.8,0,.6,2,2,2).mesh;
    const std::vector<MaxwellCellMaterial3D> material(mesh.elements.size(),{{2.,0.},1.});
    const auto matrices=assemble_maxwell_cavity_3d(mesh,material);
    const auto dense=solve_maxwell_cavity_3d(matrices,3);
    TOXAL_REQUIRE(dense.converged);
    for(double shift_scale:{.05,100.,1.e4,1.e6,1.e8}) {
        MaxwellCavitySparseOptions3D options;
        options.max_modes=3;options.max_subspace=64;options.shift_scale=shift_scale;
        options.relative_tolerance=1.e-9;
        options.shift_solve_relative_tolerance=1.e-13;
        options.projection_relative_tolerance=1.e-13;
        const auto result=solve_maxwell_cavity_shift_invert_3d(mesh,matrices,options);
        TOXAL_REQUIRE(result.converged);
        TOXAL_REQUIRE(result.modes.size()==3);
        TOXAL_REQUIRE(result.gradient_nullspace_dimension==1);
        TOXAL_REQUIRE(result.additional_zero_modes_detected==0);
        TOXAL_REQUIRE(result.operator_applications==result.subspace_dimension);
        std::vector<std::vector<double>> vectors;
        for(std::size_t j=0;j<result.modes.size();++j) {
            const auto& mode=result.modes[j];
            TOXAL_REQUIRE_NEAR(mode.vacuum_wavenumber_squared,
                               dense.modes[j].vacuum_wavenumber_squared,1.e-8);
            TOXAL_REQUIRE(mode.relative_residual<1.e-10);
            std::vector<double> x;
            for(auto edge:matrices.free_edges)x.push_back(mode.edge_field[edge]);
            const auto mx=matrices.mass.multiply(x);
            double mass=0.;for(std::size_t k=0;k<x.size();++k)mass+=x[k]*mx[k];
            TOXAL_REQUIRE_NEAR(mass,1.,1.e-9);
            for(const auto& prior:vectors) {
                double dot=0.;for(std::size_t k=0;k<x.size();++k)dot+=prior[k]*mx[k];
                TOXAL_REQUIRE_NEAR(dot,0.,1.e-9);
            }
            // The only interior scalar potential belongs to the middle node.
            std::size_t center=0;
            for(std::size_t k=0;k<mesh.nodes.size();++k) {
                const auto p=mesh.nodes[k];if(p.x==.5&&p.y==.4&&p.z==.3)center=k;
            }
            double grad=0.;
            for(std::size_t k=0;k<x.size();++k) {
                const auto edge=matrices.edges[matrices.free_edges[k]];
                if(edge[0]==center)grad-=mx[k];
                if(edge[1]==center)grad+=mx[k];
            }
            TOXAL_REQUIRE(std::abs(grad)<1.e-9);
            vectors.push_back(std::move(x));
        }
    }
}

TOXAL_TEST(maxwell_sparse_physical_ritz_limited_search_does_not_claim_convergence) {
    const auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,.8,0,.6,2,2,2).mesh;
    const std::vector<MaxwellCellMaterial3D> material(mesh.elements.size());
    const auto matrices=assemble_maxwell_cavity_3d(mesh,material);
    MaxwellCavitySparseOptions3D options;
    options.max_modes=3;options.max_subspace=5;options.shift_scale=1.e8;
    options.relative_tolerance=1.e-10;
    options.shift_solve_relative_tolerance=1.e-13;
    options.projection_relative_tolerance=1.e-13;
    const auto result=solve_maxwell_cavity_shift_invert_3d(mesh,matrices,options);
    TOXAL_REQUIRE(!result.converged);
    TOXAL_REQUIRE(result.subspace_dimension==5U);
    for(const auto& mode:result.modes) {
        TOXAL_REQUIRE(std::isfinite(mode.vacuum_wavenumber_squared));
        TOXAL_REQUIRE(mode.vacuum_wavenumber_squared>0.);
        TOXAL_REQUIRE(std::isfinite(mode.relative_residual));
    }
}
