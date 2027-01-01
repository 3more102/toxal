# Certified block response of a finite symmetric CSR operator

The optional block API encloses the represented matrix
`K = B^T A^{-1} B` for 1--16 simultaneous right-hand sides and arbitrary
trial fields X. The returned symmetric represented matrices satisfy
`L <= K <= U` in **Loewner order** (positive semidefinite differences).
They are not elementwise lower/upper bounds. Every exact real
combination v of RHS columns therefore satisfies
`v^T L v <= v^T K v <= v^T U v`.

The purpose is to preserve response correlations among simultaneous
inputs, e.g. when two declared columns coincide, rather than combining
unrelated scalar extrema. No primal solve, solver convergence,
full rank of B, or exact trial is required. Zero/duplicate columns are
permitted. This is certification of the declared finite numeric
matrix model, not physical equipment, continuum discretization,
material uncertainty, or a measurement.

For positive comparison weights w, the same weighted Young inequality
as the preceding scalar certificate establishes a strict positive
represented diagonal witness

```
A >= D = diag(d_i) > 0
d_i <= (A_ii*w_i - sum_{j != i}|A_ij|*w_j)/w_i .
```

Let R=B-A*X. Symmetry yields the exact identity

```
C = X^T B + B^T X - X^T A X = X^T B + R^T X
K - C = R^T A^{-1} R
0 <= K-C <= R^T D^{-1} R = G .
```

Each row residual and diagonal margin is obtained from the existing
exact signed binary64 product accumulator with one nearest rounding,
then expanded outward. Exact zero is recognized before rounding.
Arithmetic in the symmetric center C and Gram correction G is enclosed
outward entry by entry. The two algebraically identical orientations of
each off-diagonal C entry are intersected. No subtraction of a rounded
A*x surrogate is used.

### From entry intervals to matrix bounds

An entrywise interval is not a Loewner certificate by itself. For a
symmetric matrix S in the entry intervals [a_ij,b_ij], choose a
represented symmetric midpoint c_ij for each off-diagonal and an
outward upper bound p_i on the sum of
`max(c_ij-a_ij,b_ij-c_ij)` for j != i. Choose a lower diagonal
with outward downward rounding of a_ii-p_i. Then S-L is symmetric
weakly diagonally dominant and its diagonal is nonnegative, hence
positive semidefinite. The upper construction analogously rounds
b_ii+p_i upward so that U-S is PSD.

Apply the lower construction to C, the upper construction to C+G,
and a separate upper construction to G to obtain the returned
residual-only response bound. A finite exact proof holds for all
simultaneous directions, including a singular response Gram matrix.
The bounds need not be sharp; in particular L may have some
negative eigenvalues even though K is PSD.

The implementation requires exact symmetry of the represented CSR,
finite input vectors, positive supplied weights and IEEE binary64
nearest rounding with gradual underflow, and no unsafe fast-math.
A nonpositive rounded lower witness produces `CoercivityUnverified`
rather than a false SPD claim. Intermediate overflow or failure to
represent finite outward arithmetic produces `ArithmeticRange`;
neither status returns qualified endpoint matrices. Invalid input
throws. With m right-hand sides, work is O(m*nnz + m²*n) plus
symmetry lookups; temporary storage is O(m*n + m²). No performance
or hardware claim is inferred.

## Reproduction

```sh
bash verification/experiments/csr_block_response/run.sh CHECKOUT NEW_OUTPUT
```

The scoped native tests and benchmark run at two optimization levels.
Independent Python Fraction Gaussian elimination reconstructs exact
solutions of the represented SPD systems. Exact Schur elimination,
including zero-pivot PSD cases, independently verifies the lower and
upper matrix inequalities and residual bound. Additional exact
directional quadratic checks and a diagonal-only Gram upper control
demonstrate the distinction between element and matrix enclosures.

## Verified finite-model outcomes

Fresh exact-parent O1/O2 scoped native builds each passed 81/81 tests
(75 retained CSR, CG, refinement and scalar-goal controls; six new
block-response controls). Each replay ran 68 benchmark cases, spanning
dimensions 2--32 and blocks of 2--8 columns; 60 certificates and eight
explicit unverified weight-witness cases. The independent oracle performed
280 exact rational solution columns, 420 exact PSD matrix-difference
checks, and 1060 exact directional checks per replay. All passed. Five
deterministic scientific CSVs reproduced byte-for-byte across candidate
and fresh replay, O1 and O2.

On 15 duplicate-column cancellation directions, the exact response is
zero. The **maximum** returned correlated residual upper directional
bound was 2.303e-12; the **minimum** independent safe diagonal-only
residual upper directional control was 3.90625. This illustrates the
correlation retained on those particular declared synthetic fixtures,
not a universal improvement or execution speed claim.
