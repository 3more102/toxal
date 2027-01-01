# Discrete CSR goal-functional certificate

This opt-in numerical API encloses a specified scalar functional
`c^T A^{-1} b` for a symmetric, finite, represented binary64 sparse matrix.
It does **not** assume the primal or adjoint input is converged. It is distinct
from a residual convergence criterion or an approximate condition estimator.
It does not certify continuum, physical material, or unrepresented input data.

For positive supplied comparison weights w, use the diagonal lower witness

```
d_i <= (A_ii w_i - sum_{j != i} |A_ij| w_j) / w_i.
```

The weighted Young inequality gives
`2|v_i v_j| <= (w_j/w_i) v_i² + (w_i/w_j) v_j²`.
Exact symmetry then proves `A >= D = diag(d_i) > 0` in Loewner order.
Weights of all ones give the ordinary strict diagonal-dominance case.
Some positive-definite matrices do not have an admitted witness; no
certificate is returned for those input combinations.

Let r=b-Ax and s=c-Az for arbitrary primal x and adjoint z. The exact identity
is

```
c^T A^{-1} b = c^T x + z^T r + s^T A^{-1} r.
|s^T A^{-1} r| <= sqrt(sum s_i²/d_i) sqrt(sum r_i²/d_i).
```

The implementation accumulates each residual and weighted margin using the
existing exact signed binary64 product accumulator, rounds once, then expands
outward. The corrected center and radius use outward neighboring binary64
bounds for each arithmetic operation; the norm computation scales by
sqrt(d_i) before squaring. No stochastic assumptions or tolerance-based
promotion of an unresolved certificate are used. An exact primal or adjoint
residual gives zero correction radius. The interval still includes rounding
of the corrected center.

The implementation requires ordinary IEEE binary64, nearest-even,
gradual underflow and correctly rounded square root, and must not be compiled
with unsafe fast-math transformations. If the witness's rounded lower
enclosure is nonpositive, return `CoercivityUnverified`. If finite outward
arithmetic cannot be represented (e.g. an intermediate square overflows),
return `ArithmeticRange`. Both are abstentions; endpoint fields are usable
only for `Certified`. Invalid dimensions, nonfinite input, nonsymmetry,
nonpositive weights, or non-nearest rounding are invalid arguments.

Work consists of exact sparse row accumulation and a bounded number of
linear vector passes; symmetry verification uses CSR lookups. This is not a
solver: use any available primal and adjoint approximations. Storage is
linear in matrix dimension, plus the existing fixed-size exact accumulators.

## Reproduce

```sh
bash verification/experiments/csr_goal_certificate/run.sh CHECKOUT NEW_OUTPUT
```

The native tests and benchmark are compiled at O1/O2. Independent Python
Fraction elimination solves the represented SPD systems exactly and verifies
each final interval, center interval, weighted norm and correction-radius
bound. Near-exact and exact adjoints are compared with no correction.
No hardware or GPU claim is made.

## Verified finite numerical results

The exact-parent fresh O1/O2 replays each executed seven directed native
tests and 80 benchmark cases on matrices of dimension 2, 4, 8, 16 and 32.
Independent exact rational elimination yielded 75 certificates and five
explicit witness abstentions per replay. All admitted corrected-center,
weighted-norm, radius and functional intervals enclosed the exact
references. Four scientific CSVs from each replay are byte-identical.

For 15 comparable cases, a near-adjoint reduced the interval width relative
to the zero adjoint by a median 4125x (range 1785x--12232x); the largest
exact-adjoint width was 7.39e-13. These particular near-exact adjoints come
from deliberately known synthetic solutions, not measured solver
acceleration or a general guarantee of obtainable width.

A separate native scope, retaining the parent CSR, CG and refinement tests,
passed 75/75 cases at each optimization level (68 retained, seven new).
The scope was linked from the exact parent's CSR/parallel matvec, CG,
incomplete Cholesky, IC0 dispatch and symmetric eigen sources together with
the new certificate source. This is a scoped native build, not a full
repository CMake/CTest claim.
