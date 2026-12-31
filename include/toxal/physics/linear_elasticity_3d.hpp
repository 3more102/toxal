#pragma once

#include "toxal/fem/mesh3d.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace toxal::physics {

using ElasticVector3D = std::array<double, 3>;
using ElasticTensor6 = std::array<double, 6>; // xx, yy, zz, xy, yz, xz; tensor shear

struct IsotropicElasticMaterial3D {
    double young_modulus{};  // Pa
    double poisson_ratio{};  // -1 < nu < 0.5
};

struct DisplacementConstraint3D {
    std::size_t node{};
    ElasticVector3D value{}; // Cartesian components, metres
    // The default prescribes the full vector. False components remain free.
    std::array<bool,3> active{true,true,true};
};

struct ElasticFaceTraction3D {
    fem::BoundaryFace3D face{};
    ElasticVector3D traction{}; // applied global Cartesian traction, Pa
};

struct LinearElasticity3DProblem {
    fem::TetrahedralMesh3D mesh;
    // Exactly one isotropic, small-strain linear material per tetrahedron.
    std::vector<IsotropicElasticMaterial3D> cell_materials;
    // At most one record per vertex; select the constrained Cartesian axes.
    std::vector<DisplacementConstraint3D> prescribed_displacements;
    // Optional one constant body-force density (N/m^3) per tetrahedron.
    std::vector<ElasticVector3D> cell_body_force_density;
    // Optional isotropic thermal eigenstrain: alpha[e] * delta_T[e].
    // Supply both cellwise arrays (one entry per tetrahedron), or neither.
    // Negative temperature changes and negative expansion coefficients are valid.
    std::vector<double> cell_thermal_expansion_per_kelvin;
    std::vector<double> cell_temperature_change_kelvin;
    // Optional constant applied traction on individually selected exterior faces.
    std::vector<ElasticFaceTraction3D> face_tractions;
    // Opt in to the nodal support-reaction and free-equilibrium diagnostic.
    bool recover_nodal_force_residual{};
};

struct LinearElasticity3DResult {
    std::vector<ElasticVector3D> displacement; // metres, one per vertex
    std::vector<ElasticTensor6> cell_strain;    // total symmetric displacement strain
    std::vector<ElasticTensor6> cell_stress;    // C:(cell_strain - thermal_strain), Pa
    double strain_energy_joules{};             // 0.5 * integral(sigma:elastic_strain)
    linalg::SolverResult linear_solver;
    // Internal minus applied force, in newtons, in mesh node order. Each
    // prescribed component is support force on the body. Free components
    // represent equilibrium residuals and should be near zero.
    // Empty if not requested or the linear solve did not converge.
    std::vector<ElasticVector3D> nodal_force_residual_N;
};

// Experimental 3D continuous P1 tetrahedral, isotropic, linear elasticity.
// Symmetric Galerkin stiffness, consistent constant body/face loads, and
// symmetric displacement elimination. Each connected component needs
// independent constraints that remove all six rigid body modes.
// Includes prescribed, cellwise isotropic thermal eigenstrain; temperature
// is an input, not a solved or bidirectionally coupled thermal field.
// Omits geometric/material nonlinearity, contact, arbitrary directional
// constraints and pointwise recovered boundary tractions.
[[nodiscard]] LinearElasticity3DResult solve_linear_elasticity_3d(
    const LinearElasticity3DProblem& problem,
    const linalg::SolverOptions& solver_options = {}
);

// Sensitivity of J = sum_node weights[node] dot displacement[node] with
// fixed elastic materials, constraints, geometry and nonthermal loads.
// Temperature change and expansion coefficients are independent cell inputs;
// both arrays must be supplied. The adjoint has homogeneous prescribed DOFs,
// including when the primal has nonzero prescribed displacement.
struct ElasticThermalSensitivity3DResult {
    LinearElasticity3DResult forward;
    linalg::SolverResult adjoint; // Cartesian DOFs, mesh node order
    double objective{};
    std::vector<double> d_objective_d_cell_temperature;
    std::vector<double> d_objective_d_cell_expansion;
};

// One native stiffness assembly, two linear solves using the same eliminated
// symmetric matrix; IC(0), when selected, is cached across the two solves.
// Throws on nonconverged primal or adjoint. This is a prescribed eigenstrain
// derivative, not a heat-equation, constitutive or shape sensitivity.
[[nodiscard]] ElasticThermalSensitivity3DResult
solve_elastic_thermal_sensitivity_3d(
    const LinearElasticity3DProblem& problem,
    std::span<const ElasticVector3D> objective_weights,
    const linalg::SolverOptions& solver_options = {});

} // namespace toxal::physics
