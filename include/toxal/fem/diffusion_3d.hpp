#pragma once

#include "toxal/fem/conductivity_3d.hpp"
#include "toxal/fem/h1_space_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"

#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace toxal::fem {

using ScalarField3D = SpatialScalarField3D;

struct DirichletConstraint3D {
    std::size_t node{};
    double value{};
};

struct DirichletBoundaryFace3D {
    BoundaryFace3D face{};
    ScalarField3D value;
};

struct NeumannBoundaryFace3D {
    BoundaryFace3D face{};
    // Outward physical flux q_n = -(K grad(u)) dot n.
    ScalarField3D outward_flux;
};

struct RobinBoundaryFace3D {
    BoundaryFace3D face{};
    // Outward flux q_n = h * (u - u_infinity), with finite h >= 0.
    ScalarField3D transfer_coefficient;
    ScalarField3D ambient_value;
};

struct ScalarDiffusion3DProblem {
    TetrahedralMesh3D mesh;
    ScalarField3D diffusivity;
    // Optional spatial volumetric source density; an empty callback means zero.
    ScalarField3D source;
    std::vector<DirichletConstraint3D> dirichlet_constraints;
    std::vector<DirichletBoundaryFace3D> dirichlet_faces;
    std::vector<NeumannBoundaryFace3D> neumann_faces;
    std::vector<RobinBoundaryFace3D> robin_faces;
    // Select one material representation: spatial scalar, spatial SPD tensor,
    // or one positive isotropic coefficient per tetrahedron in mesh.elements order.
    SymmetricTensorField3D diffusivity_tensor{};
    std::vector<double> cell_diffusivity{};
    // One symmetric SPD tensor per tetrahedron in mesh-global axes.
    // Mutually exclusive with spatial scalar/tensor and cell scalar materials.
    std::vector<SymmetricTensor3D> cell_diffusivity_tensors{};
    // Optional finite volumetric source density per tetrahedron (W/m^3).
    // Additive to `source` at every quadrature point; an empty spatial callback
    // contributes zero. Negative means cooling.
    // If nonempty, follows mesh.elements order and must cover every cell.
    std::vector<double> cell_source{};
    // Refuse arbitrary temperature references on disconnected, floating solids.
    // Default false preserves compatible pure-Neumann gauge behavior.
    bool require_anchored_components{};
    // Opt-in positive higher-order stationary Robin integration. Default
    // preserves historical degree-two callback sampling and outputs.
    // DegreeFourPositive integrates affine h and ambient P1 cubic
    // products exactly on planar faces, not arbitrary spatial callbacks.
    RobinFaceQuadrature3D robin_quadrature{RobinFaceQuadrature3D::DegreeTwo};
};

struct ScalarDiffusion3DResult {
    // Physical field with the volume-mean convention on unanchored components.
    std::vector<double> values;
    // CG iterate and residual for its actual, temporarily pinned linear system.
    linalg::SolverResult linear_solver;
};

// Solves -div(K grad(u)) = f with continuous P1 tetrahedral elements.
// Dirichlet data may be supplied as vertex constraints or exterior faces.
// Neumann and Robin data are integrated on validated exterior triangular faces.
// Unassigned faces are insulated. Each connected component needs a Dirichlet
// value or positive Robin transfer to be anchored. Otherwise, source and
// outward-flux loads must balance; the returned solution then has zero
// volume-weighted mean on that component.
[[nodiscard]] ScalarDiffusion3DResult solve_scalar_diffusion_3d(
    const ScalarDiffusion3DProblem& problem,
    const linalg::SolverOptions& solver_options = {}
);

// Steady P1 solve with additional preassembled signed source loads (W) in
// mesh-node order, including constrained nodes. An empty span means no load.
// Existing cell/spatial sources and boundary loads remain additive.
[[nodiscard]] ScalarDiffusion3DResult solve_scalar_diffusion_3d_with_assembled_load(
    const ScalarDiffusion3DProblem& problem, std::span<const double> assembled_source_W,
    const linalg::SolverOptions& solver_options = {});

// Matrix-free stationary P1 scalar diffusion. Exactly one positive
// isotropic cell_diffusivity or validated anisotropic cell_diffusivity_tensors
// per tetrahedron; spatial material callbacks are excluded. Tensor mode uses
// extended-precision direct contraction of physical gradients with the
// original validated tensor, and scatter before binary64 output. Scalar mode
// stores weighted gradients; tensor mode stores physical gradients, tensor
// coefficients and volume (neither stores element matrices or global CSR).
// Robin uses rank-one
// quadrature factors. All existing source and boundary types, assembled
// nodal loads, and compatible pure-Neumann gauges are retained. CG supports
// None and Jacobi only. No IC(0) factor or global CSR is constructed.
struct MatrixFreeDiffusion3DResult {
    ScalarDiffusion3DResult forward;
    std::size_t operator_applications{}; // all physical and CG actions
    std::size_t stored_volume_factors{}; // one scalar factor or tensor record per cell
    std::size_t stored_robin_factors{};  // one nonzero-weight quadrature per face
};
[[nodiscard]] MatrixFreeDiffusion3DResult solve_scalar_diffusion_matrix_free_3d(
    const ScalarDiffusion3DProblem& problem,
    const linalg::SolverOptions& solver_options = {},
    std::span<const double> assembled_source_W = {});

// Unconstrained tensor volume-only action K*u on a declared P1 mesh.
// Uses exactly the matrix-free tensor kernel (no source, boundary or solve).
// Zero constant action is exact; finite output is checked. No forward-error
// certificate for ill-conditioned assembled systems.
[[nodiscard]] std::vector<double> apply_matrix_free_tensor_volume_3d(
    const TetrahedralMesh3D&,std::span<const SymmetricTensor3D>,
    std::span<const double> nodal_values);

// Discrete adjoint for a fixed linear nodal objective J = sum(w_i*u_i).
// Exactly one positive isotropic cell_diffusivity per tetrahedron is needed;
// scalar/tensor callbacks and cell tensors are not differentiable by this API.
// Existing spatial/cell source and fixed Dirichlet/Neumann/Robin data are
// supported. All connected components must be physically anchored; arbitrary
// pure-Neumann gauge sensitivities are deliberately excluded.
// The direct and adjoint solves share one assembled constrained matrix.
// Derivatives refer to independent per-cell conductivity and additive
// source-density parameters with objective weights and boundary data held fixed.
// Throws on invalid inputs or a nonconverged forward/adjoint solve.
struct ScalarDiffusionSensitivity3DResult {
    ScalarDiffusion3DResult forward;
    linalg::SolverResult adjoint;
    double objective{};
    // Actual factor builds for the reused strict IC(0) cache (zero for
    // other preconditioners); both solves use the same assembled operator.
    std::size_t ic0_factor_builds{};
    std::vector<double> d_objective_d_cell_diffusivity;
    std::vector<double> d_objective_d_cell_source;
};

[[nodiscard]] ScalarDiffusionSensitivity3DResult
solve_scalar_diffusion_sensitivity_3d(
    const ScalarDiffusion3DProblem& problem,
    std::span<const double> objective_weights,
    const linalg::SolverOptions& solver_options = {}
);

} // namespace toxal::fem
