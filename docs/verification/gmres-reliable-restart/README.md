# Reliable GMRES restart after optimistic happy breakdown
A near-zero new Arnoldi direction indicates an approximately invariant
Krylov subspace; it does not imply the rounded physical iterate satisfies
the original equation. Previously GMRES terminated after such a cycle if
the independently recomputed native true residual b-A*x missed the target,
even if the residual was much smaller than at the start of that cycle and
further Arnoldi steps were allowed.

The native solver now restarts from the freshly recomputed residual when
the audited norm strictly improves. A happy-breakdown cycle that does
not improve the audited residual terminates with explicit stagnation.
The original iteration ceiling and tolerance relative to the **initial**
physical residual remain unchanged; genuine Arnoldi/Givens/Hessenberg
failures are not reclassified as successful happy breakdown. Only the
reliable-restart path lazily retains an additional n-vector for the best
audited retry iterate. If the retry subsequently fails or reaches the
budget, the returned solution and norm cannot be worse than that
checkpoint. This does not guarantee convergence at arbitrary tolerance,
and the certified residual is still the normal native binary64 b-A*x.

Reproduce the native benchmark in
`verification/experiments/verify_gmres_reliable_restart.cpp` against
the native core, passing an existing output directory. The Python
companion independently constructs normalized tridiagonal diffusion
and upwind-like algebraic matrices, uses SciPy sparse direct solve and
known dyadic solutions, audits the exported binary64 residual norm, and
computes the exact dyadic row residual of the returned binary64 field
using rational arithmetic. The latter is separately labeled: a native
binary64 stopping criterion is not an arbitrary-precision certificate,
particularly around machine epsilon. The benchmark is a numerical
test, not a physical transport or device qualification.
