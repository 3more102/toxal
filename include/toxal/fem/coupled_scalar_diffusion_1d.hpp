#pragma once
#include "toxal/linalg/conjugate_gradient.hpp"
#include <span>
namespace toxal::fem {
// Generic dimensionless two-field anchored 1D graph. n interior pairs, n+1
// edges per field, including edges to zero-valued Dirichlet endpoints.
// Exchange gamma_i*(u_i-v_i) is symmetric and nonnegative.
// Unknowns and RHS are interleaved u0,v0,u1,v1,... .
struct CoupledScalarDiffusion1D {
    std::vector<double> u_edge,v_edge,exchange;
};
enum class CoupledScalarBlockBasis { Fields, SumDifference };
struct CoupledScalarBlockResult {
    linalg::SolverResult solver;
    double original_residual_norm{};
    std::size_t inverse_applications{},factor_coefficients{};
};
// Assembles the original symmetric CSR from the declared conductances.
[[nodiscard]] linalg::CsrMatrix assemble_coupled_scalar_diffusion_1d(
    const CoupledScalarDiffusion1D&);
// Fixed SPD preconditioner: exact tridiagonal principal field blocks, or
// rotate orthogonally into sum/difference coordinates and solve their two
// tridiagonal principal blocks before mapping back. The original unrotated
// CSR remains the CG operator. Strongly coupled equal-diffusion fields
// decouple exactly in the rotated basis in exact arithmetic.
// SolverOptions.preconditioner must be None. No runtime or physical claim.
[[nodiscard]] CoupledScalarBlockResult solve_coupled_scalar_block_cg_1d(
    const CoupledScalarDiffusion1D&,std::span<const double> rhs,
    CoupledScalarBlockBasis basis,const linalg::SolverOptions& = {},
    std::span<const double> initial_guess={});
// Independently callable fixed inverse action for diagnostics and verification.
[[nodiscard]] std::vector<double> apply_coupled_scalar_block_inverse_1d(
    const CoupledScalarDiffusion1D&,std::span<const double> rhs,
    CoupledScalarBlockBasis basis);
}
