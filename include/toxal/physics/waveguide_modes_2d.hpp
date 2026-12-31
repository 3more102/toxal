#pragma once

#include "toxal/fem/mesh2d.hpp"
#include "toxal/linalg/sparse_symmetric_eigen.hpp"

#include <cstddef>
#include <vector>

namespace toxal::physics {

// Scalar slab-waveguide reductions for propagation along x and a transverse
// y-z cross-section. TE_Ez solves for transverse E_z; TM_Hz solves for H_z.
enum class WaveguidePolarization2D {
    TE_Ez,
    TM_Hz
};

struct WaveguideMaterial2D {
    double relative_permittivity{1.0};
    double relative_permeability{1.0};
};

struct WaveguideModeProblem2D {
    fem::TriangleMesh2D mesh;
    std::vector<WaveguideMaterial2D> materials; // one lossless material per triangle
    double vacuum_wavelength_m{};
    double cladding_index{};
    WaveguidePolarization2D polarization{WaveguidePolarization2D::TE_Ez};

    // Homogeneous scalar-field Dirichlet constraints. An empty list constrains
    // every exterior mesh vertex. Unconstrained exterior edges have natural
    // homogeneous Neumann conditions; this permits symmetry/truncation planes.
    std::vector<std::size_t> dirichlet_boundary_nodes;
};

struct WaveguideMode2D {
    double effective_index{};
    double propagation_constant_per_m{};
    double propagation_constant_squared_per_m2{};
    double core_confinement_factor{}; // weighted scalar energy in cells above the cladding index
    std::vector<double> scalar_field; // full mesh-vertex ordering; zero on constrained nodes
    double relative_residual{}; // dimensionless light-line-shifted Ritz pencil
    double light_line_index_squared_gap{}; // n_eff^2 - n_cladding^2, directly solved
    double light_line_gap_residual_bound{}; // discrete eigenvalue residual bound
};

struct WaveguideModesResult2D {
    std::vector<WaveguideMode2D> modes; // descending effective-index order
    std::size_t constrained_nodes{};
    std::size_t free_nodes{};
    std::size_t subspace_dimension{};
    std::size_t mass_solve_iterations{};
    bool converged{};
    std::size_t unresolved_light_line_candidates{}; // intervals overlap a strict bound
};

// P1 triangular FEM for lossless, isotropic, piecewise-constant materials.
// Dimensionless light-line shifted sparse generalized Krylov/Rayleigh-Ritz; only
// its projected subspace is dense and is limited to 512 dimensions. Light-line
// candidates may include finite-window continuum modes. Bound-ambiguous Ritz
// pairs are omitted and convergence is marked false. This is a scalar
// reference solver, not full-vector Maxwell FEM.
[[nodiscard]] WaveguideModesResult2D solve_waveguide_modes_2d(
    const WaveguideModeProblem2D& problem,
    std::size_t max_modes = 6,
    const linalg::SparseSymmetricEigenOptions& eigen_options = {});

} // namespace toxal::physics
