# Experimental graph algebraic multigrid (stationary scalar diffusion)

The public `toxal/linalg/algebraic_multigrid.hpp` provides a fixed V-cycle
preconditioner for native conjugate gradients on a deliberately restricted
class: finite exactly symmetric nonempty scalar graph matrices, positive
diagonal, nonpositive off-diagonal, exact represented weak diagonal
dominance, and at least one positive row sum in each connected component.
This certifies positive definiteness since the quadratic form is a sum of
positive conductance edge energies and nonnegative anchor energies; each
component has an anchor. No geometry, grid dimensions or ordering supplied.

Deterministic graph seed order and strongest conductance aggregation (ties
by vertex index) create disjoint connected aggregates. Piecewise-constant
prolongation and transpose restriction induce a Galerkin coarse graph.
Internal conductance edges cancel, external conductances and anchors sum;
one shared edge reduction produces both transpose entries. Binary64 coarse
coefficients are rounded; represented row signs are re-certified using native
exact binary64 accumulators. If representation destroys dominance or component
anchoring, the hierarchy is rejected rather than silently shifted. This is
not a universal AMG for arbitrary SPD matrices or extreme contrasts.

Each V-cycle executes forward Gauss-Seidel from zero, recursively corrects
the restricted residual, then uses transpose backward Gauss-Seidel. A small
terminal (bounded 1..64 unknowns) uses long-double dense Cholesky; a bounded
hierarchy stopping above that size uses symmetric GS at the last level.
The resulting fixed inverse is symmetric positive definite in exact
arithmetic. Native PCG validates its actual true residual, not only iterative
recurrence. Every solve builds one hierarchy; it reuses that hierarchy across
all inverse applications. The standalone single-cycle diagnostic builds its
own hierarchy and is not a cached repeated solve API.

Example:

```cpp
#include <toxal/linalg/algebraic_multigrid.hpp>
using namespace toxal::linalg;
// Build an anchored scalar diffusion M-matrix and matching rhs first.
SolverOptions opts; // preconditioner must remain None for AMG
opts.relative_tolerance = 1e-10;
const auto solution = solve_algebraic_multigrid_cg(matrix, rhs, opts);
if (!solution.solver.converged) {
    // No convergence claim; inspect true residual and diagnostic message.
}
```

Options: aggregate size 2..8, terminal size 1..64, maximum levels 1..64.
Defaults 4, 16, 32. Existing ordinary CG, IC0 and Cartesian FVM multigrid
interfaces and implementations are unchanged. The new method targets graph
diffusion and permuted ordering, not arbitrary FEM matrices with positive
off-diagonals, vector mechanics, nonlinear or transient coupling, GPU, or
physical certification.
