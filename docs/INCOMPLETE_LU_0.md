# Experimental sparse nonsymmetric ILU(0)

`toxal/linalg/incomplete_lu.hpp` exposes a natural-order row-equilibrated
incomplete LU factorization for finite nonsymmetric square CSR systems.
Each nonzero row is divided by its maximum absolute coefficient.
Eliminate lower entries in sorted order, updating only the original
off-diagonal sparsity pattern; diagonal slots are retained. No reordering,
pivot permutation, dynamic fill, or dense matrix is used. The solve is
forward and backward sparse substitution applied to the row-scaled RHS.

Two explicit preconditioner selections:
- `PreconditionerType::IncompleteLu0`: strict, requires every diagonal
  slot; rejects a factor pivot below magnitude 1e-6 after row equilibration.
- `PreconditionerType::SafeguardedIncompleteLu0`: insert missing diagonal
  slots only, replace a tiny pivot with signed 1e-6 (original diagonal sign
  for exactly zero). This modifies the preconditioner, **never** original A.

The same factor is reused during one actual native GMRES or BiCGSTAB solve.
Both use right preconditioning and preserve the independently recomputed
original-system residual convergence criterion. Zero rows, invalid values,
unrepresentable numerics or strict pivot failures throw; breakdowns of the
original iterative solve are still possible. The guard is not a nonsingularity
certificate, a condition-number estimate, or a guaranteed rescue method.

SolverResult carries stored factor nonzeros, modified pivot count, smallest
row-scaled final pivot magnitude and largest unit-lower multiplier. The
standalone factor exposes the same diagnostics. None/Jacobi and CG/IC(0)
interfaces remain unchanged. This is a generic numerical solver option,
not a new convection-diffusion PDE discretizer or a hardware simulation.
