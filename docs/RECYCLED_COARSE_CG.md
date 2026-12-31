# Experimental balanced recycled coarse-space conjugate gradients

The native RecycledCoarseCg object owns an immutable exact CSR copy. It uses
the original matrix A in the existing native conjugate gradient solver.
A must be SPD; exact finite symmetry and positive diagonal are checked, but
not a complete SPD proof. The base inverse is identity, Jacobi or strict
natural-order IC(0), with a reusable factor in the latter case.

For a supplied low-rank basis Z define

    E = Z^T A Z, Q = Z E^-1 Z^T
    M^-1 = Q + (I-QA) B^-1 (I-AQ).

This is the balanced coarse correction. In exact arithmetic, positive
definite M^-1 when the base B is SPD and E is SPD, and M^-1 A Z=Z.
The implementation does not solve a singular deflated system or modify A.
Each native PCG call holds the inverse fixed.

The object accepts additional declared coarse vectors or completed native
solution snapshots between solves. All candidate vectors are checked before
a staged build. Two-pass Euclidean Gram-Schmidt drops near-dependent
vectors; capacity refusals are tracked separately. The retained basis and
A-times-basis are stored, and the bounded coarse Gram Cholesky is rebuilt
only when new vectors are accepted. A failure cannot publish a partial
basis update. The object is not thread-safe and has no changing-matrix
recycling claim. Strict IC(0) does not silently shift or fall back.

The balanced action uses stored AZ to apply the left/right projections
without extra sparse matvecs per inverse; it incurs O(N m) vector work.
The original native solver independently checks its true residual, and
this wrapper additionally recomputes the original CSR residual and
reports whether convergence meets the original initial-residual threshold.
An exhausted solver is not marked validated. Timing/iteration and
storage diagnostics expose the cost of the extra basis and inverse work.

The benchmark compares clustered diagonal SPD and generic stationary
diffusion graph systems. Supplied analytic low-frequency vectors and
previous native solution snapshots form useful or unhelpful coarse spaces
depending on the RHS. Independent SciPy sparse solves and complete small
inverse-action symmetry/eigenvalue checks test the actual method. No
automatic universal speedup, arbitrary SPD certification, hardware or
physical-design claim is made.
