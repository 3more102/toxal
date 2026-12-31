# Optional strong-connection block smoother for graph AMG

The existing anchored scalar diffusion M-matrix contract, exact row
dominance/symmetry checks and Galerkin aggregation/coarsening remain
unchanged. Set smoother_block_size > 1 to enable an independent
strong-connection block partition on every non-dense-terminal level.
Default size 1 preserves the original point symmetric GS path.

At each vertex, compute its strongest incident positive conductance.
A connection is eligible for block growth only if its weight is at
least strong_connection_ratio times the larger of the two endpoint
maxima. Use deterministic ascending seed and greedy strongest eligible
edge (ties by vertex index), bounded by smoother_block_size (1..64).
Each disjoint principal block includes the original diagonal and all
within-block graph couplings. Factor it with checked positive
long-double Cholesky; no shift or altered equations. Singleton vertices
are valid blocks. Partition and factors are fixed throughout PCG.

Replace forward point GS with forward principal-block GS from zero.
Apply the identical recursive Galerkin correction, then reverse block
GS. A non-dense terminal uses symmetric block GS. Exact principal
solves and transpose ordering give a fixed symmetric positive inverse
in exact arithmetic under the existing SPD contract. Actual native CG
still checks its original true residual. No arbitrary SPD, indefinite,
vector or material-specific model support is added.

Per-level diagnostic block count, maximum size and number of allocated
factor entries are reported; dense-terminal levels have zero smoother
statistics. Full dense block storage is bounded by block_size*N per
level, plus original hierarchy; setup and sweep arithmetic may cost
more than point GS even when iteration count drops. The coarse graph
and its numerical-range rejection behavior remain unchanged.

Example:
```cpp
toxal::linalg::AlgebraicMultigridOptions amg;
amg.smoother_block_size = 32;
amg.strong_connection_ratio = .25;
auto result = toxal::linalg::solve_algebraic_multigrid_cg(A, rhs, opts, amg);
```

The verification fixtures are anchored resistor/diffusion graph
matrices with exact powers-of-two directional conductance contrast,
some rotated/permuted or mixed-direction. Point and strong-block
paths share matrix/RHS and coarse hierarchy. Compare actual residual,
independent sparse direct field, 50-step and full budget stops, and
full independently reconstructed small V-cycle inverse eigenvalues.
Small residual at high condition number does not bound field error.
These finite mathematical experiments do not establish universal
mesh-independent convergence or timing benefit. No device, hardware,
physical accuracy or manufacturing claim.
