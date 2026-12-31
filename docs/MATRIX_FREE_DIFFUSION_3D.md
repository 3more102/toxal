# Experimental matrix-free stationary P1 scalar diffusion

`toxal/fem/diffusion_3d.hpp` exports
`solve_scalar_diffusion_matrix_free_3d`. Provide one positive isotropic
`cell_diffusivity` for every tetrahedron. Existing cell/spatial source,
assembled nodal loads, Dirichlet node/face values, Neumann outward flux,
Robin boundary transfer/ambient, and compatible pure-Neumann gauges are
supported through the same validated assembly-data path as the CSR solver.
Spatial conductivity callbacks and anisotropic tensors are intentionally
outside this implementation. Select None or Jacobi CG; IC(0) requires explicit
matrix entries and is deliberately refused.

For a P1 tetrahedron with constant isotropic k, store the three weighted
gradients g_i = sqrt(k V) grad(N_i), i=1,2,3 (nine numbers per cell).
Compute the flux-like vector

```text
s = sum_{i=1..3} g_i (u_i-u_0)
y_i += g_i dot s       i=1..3
y_0 -= sum_{i=1..3} g_i dot s
```

This is the variational gradient action, not storage of a local 4x4
stiffness or globally assembled CSR. A uniform constant field has exactly
zero volume difference. A Robin quadrature term stores its rank-one vector
sqrt(h*w) N and applies its outer product by two vector contractions.
The actual Jacobi diagonal is the sum of squared weighted gradients,
including the reconstructed g_0, and Robin factor squares. Fixed rows are
identities; their columns are removed by masking the input. Nonzero fixed
values are lifted by a full physical operator action and moved to the RHS.
The returned physical field follows the legacy gauge convention.

The native CG implementation uses an explicit fixed SPD operator callback
only on this path. It retains existing residual replacement, scaled-dot
and true-residual certification; CSR paths and IC(0) caching are unchanged.
The matrix-free action itself uses ordinary binary64 element scatter (not
the CSR exact-dot exceptional range fallback), so it does not claim
equivalence under extreme arithmetic scaling. Nonrepresentable gradient
weights or diagonal values fail explicitly. Results include actual operator
application count and number of volume/Robin factors.

This is matrix-free at the global FEM operator level, with partial
assembly of local gradient/quadrature factors. It is stationary scalar FEM,
not Maxwell, a transient solver, GPU, all-material or hardware qualification.
Mesh validation and topology data still allocate memory; no universal
memory or runtime reduction is promised.
