#pragma once

#include "toxal/linalg/conjugate_gradient.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace toxal::fem {

struct Poisson1DProblem {
    double length{1.0};
    std::size_t elements{20};
    double conductivity{1.0};
    std::function<double(double)> source;
    double left_value{0.0};
    double right_value{0.0};
};

struct Poisson1DResult {
    std::vector<double> coordinates;
    std::vector<double> values;
    linalg::SolverResult linear_solver;
};

// Solves -(k*u')' = f on [0, length] with prescribed endpoint values.
// Uses uniform linear P1 elements and two-point Gauss quadrature.
[[nodiscard]] Poisson1DResult solve_poisson_1d(
    const Poisson1DProblem& problem,
    const linalg::SolverOptions& solver_options = {}
);

// Continuous quadratic Lagrange elements on the same uniform interval.
// Full mode solves all 2*elements+1 nodal unknowns (including identity rows
// for the endpoints). Condensed mode analytically eliminates each unique
// element midpoint, solves only elements+1 vertex unknowns, and reconstructs
// the full quadratic field. The native CG result describes its actual
// solved system; in condensed mode its solution has vertex size, while
// coordinates and values always contain every quadratic node.
enum class Poisson1DQuadraticSolve { Full, Condensed };
struct Poisson1DQuadraticResult {
    std::vector<double> coordinates;
    std::vector<double> values;
    linalg::SolverResult linear_solver;
    // Independently reconstructed full, free-node Galerkin residual and
    // convergence against the full system's initial free residual norm.
    double full_initial_residual_norm{};
    double full_residual_norm{};
    bool full_system_converged{};
};

// Constant positive conductivity, spatial source, prescribed endpoints.
// Exact stiffness; three-point Gauss-Legendre source quadrature (degree 5).
// This is a 1D numerical FEM method; no 3D or physical validation implied.
[[nodiscard]] Poisson1DQuadraticResult solve_poisson_1d_p2(
    const Poisson1DProblem& problem,
    Poisson1DQuadraticSolve mode = Poisson1DQuadraticSolve::Condensed,
    const linalg::SolverOptions& solver_options = {}
);

} // namespace toxal::fem
