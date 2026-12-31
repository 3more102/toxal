#pragma once
#include "toxal/fem/mesh2d.hpp"
#include "toxal/linalg/sparse_symmetric_eigen.hpp"
#include <optional>
namespace toxal::optics {
// Scalar Ez closed mathematical 2D cavity: -Laplacian u = (omega/c)^2 eps_r u,
// u=0 on every exterior edge. Positive real nondispersive cell eps_r, mu_r=1.
// No vector Maxwell modes, open radiation, Q, longitudinal variation or loss.
struct ScalarCavityProblem2D {
    fem::TriangleMesh2D mesh;
    std::vector<double> cell_relative_permittivity;
};
struct ScalarCavityMatrices2D {
    linalg::CsrMatrix stiffness, mass; // normalized x/L; mass has epsilon_r
    std::vector<std::size_t> free_nodes; // global node ids, ascending
    double length_scale_m;
};
struct ScalarCavityMode2D {
    double scaled_eigenvalue; // (omega L/c)^2
    double vacuum_wavenumber_per_m;
    double frequency_hz;
    std::vector<double> nodal_field; // full nodes, boundary zero; u^T M_scaled u=1
    double relative_original_residual; // ||Kx-lambda Mx||/(||Kx||+|lambda|||Mx||)
    std::optional<double> relative_gap_to_next; // adjacent computed mode only
};
struct ScalarCavityResult2D {
    std::vector<ScalarCavityMode2D> modes;
    std::size_t free_nodes,constrained_nodes,subspace_dimension,operator_applications,linear_iterations;
    double maximum_mass_orthogonality_error;
    bool converged; // requested Ritz residuals, not global spectral-order certificate
};
[[nodiscard]] ScalarCavityMatrices2D assemble_scalar_optical_cavity_2d(
    const ScalarCavityProblem2D& problem);
// Largest sparse generalized eigenpairs of swapped mass/stiffness pencil,
// corresponding to smallest positive original Ritz eigenvalues.
// A fully Dirichlet conforming mesh gives SPD stiffness; original residual
// independently screened before converged=true.
[[nodiscard]] ScalarCavityResult2D solve_scalar_optical_cavity_2d(
    const ScalarCavityProblem2D& problem,
    const linalg::SparseSymmetricEigenOptions& options={});
}
