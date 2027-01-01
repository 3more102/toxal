# Verified residual GMRES for general sparse systems

This opt-in C++20 SDK routine uses the existing restarted GMRES as a
correction generator but **does not use its rounded matrix-vector residual
to accept the final iterate**. No existing GMRES, PDE, or desktop call is
silently switched to the new API.

## Contract and algorithm

For canonical finite binary64 CSR entries and vectors, let

```
r_i = b_i - sum_j A_ij x_j
R(x) = max_i |r_i|
tau = max(absolute_tolerance, relative_tolerance * max_i |b_i|)
```

Both expressions are evaluated over the exact real values represented by
the inputs. Each row uses the existing fixed-width exact product
accumulators (base exponent -2148); positive and negative contributions
are subtracted as integers. Comparing the unsigned magnitude integers
provides the exact infinity-norm maximum and exact tolerance decision,
including products below the minimum subnormal. The reported lower/upper
binary64 endpoints are adjacent floats enclosing the value; equality of
endpoints indicates exact representability. The decision never compares
rounded bracket endpoints.

Starting from the supplied initial iterate (or zero):

1. Audit the exact residual and check the exact target.
2. Round the defect once per row and use existing restarted GMRES to solve
   the correction equation. Retain a finite correction at the declared
   Arnoldi iteration limit, not one from an earlier breakdown.
3. Try the full correction, then bounded dyadic backtracks. Compute each
   candidate using fused multiply-add; accept it only if the exact
   residual strictly decreases, or return the last audited iterate.
4. Stop on exact target, outer limit, inner breakdown, representable
   stagnation, or defect outside binary64 (nonfinite rounded row or all
   rounded rows zero while the exact gate still fails).

The absolute tolerance is finite and nonnegative; relative tolerance is
in [0,1), both not zero; restart and inner/outer limits are positive;
backtrack limit is at most 52. The target is relative to the RHS infinity
norm, not the initial residual. A zero RHS with zero absolute tolerance
therefore requires an exact zero residual. Nearest-even binary64 with
gradual underflow is required and checked. Do not compile with unsafe
floating-point reassociation or fast-math. Supported inner
preconditioners are None, Jacobi, strict ILU(0), and safeguarded ILU(0).
Input or preconditioner contract violations can throw; reported numerical
inner failures preserve the last audited iterate.

```cpp
#include <toxal/linalg/verified_gmres.hpp>
#include <array>
using namespace toxal::linalg;
auto A = CsrMatrix::from_triplets(2, 2, {{0,0,3},{0,1,1},{1,1,2}});
std::array<double,2> b{4,2};
VerifiedGmresOptions options;
options.relative_tolerance = 0;
options.absolute_tolerance = 1e-12;
auto result = solve_verified_gmres(A, b, options);
if (result.converged) {
    // Only the exact stated algebraic residual gate has passed.
}
```

## Reproduction and limitations

From a complete source tree, build the core and tests normally with
CMake. Then run the native sweep and independent exact-rational verifier:

```bash
bash verification/experiments/verified_gmres/run.sh \
  build/libtoxal_core.a /tmp/verified-gmres-evidence
```

The CSVs record actual input entries, initial and final iterates,
tolerances, adjacent residual/target bounds, outcomes and iteration
ledgers. Python's independent Fraction oracle reconstructs exact residuals
and targets and solves nonsingular test systems independently. It checks
the exposed intervals and acceptance predicate without depending on the
C++ exact arithmetic code. Its results are specific to the exercised
systems and budgets.

The finite accumulator work is approximately O(nnz + rows) per audit
for fixed binary64 precision, with O(rows) defect/candidate storage plus
the existing GMRES workspace. Extra audits/backtracking cost time. No
speedup, general convergence, uniqueness, condition-number estimate,
forward-error guarantee, numerical PDE error or physical certification
is implied. A tiny residual can still correspond to an inaccurate
solution of an ill-conditioned matrix. An unrepresentable defect is
withheld rather than falsely called converged; this implementation does
not rescale the correction to recover all extreme-range cases.
