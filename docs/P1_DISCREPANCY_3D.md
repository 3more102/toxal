# Exact-integration P1 field discrepancy on a common tetrahedral mesh

The existing callback-based `compute_error_norms_3d` evaluates a field
against a continuous supplied exact value and gradient using positive
Duffy quadrature. This separate, opt-in API compares **two actually
represented nodal P1 fields on the same validated mesh**. It computes the
unweighted L2 norm, positive cellwise-weighted L2 norm, Cartesian gradient
L2 seminorm, and positive-definite tensor conductivity energy seminorm.
It returns local and global norms. Empty material spans mean unit mass
weight and identity conductivity. It does not compare different meshes,
certify continuum discretization error, or claim physical validation.

For a tetrahedron of volume V, its error nodal values d_i and affine
gradient g, exact P1 polynomial integration gives

    L2^2 = V/20 * (sum(d_i^2) + (sum d_i)^2)
    mass-weighted L2^2 = rho * L2^2
    gradient L2^2 = V * (g^T g)
    conductivity energy^2 = V * (g^T K g)

where rho is positive and K is cellwise constant, symmetric and numerically
positive definite. The global squared quantities sum over cells. The API
does not combine quantities with potentially different physical dimensions.

The linear geometry has cofactor-vector gradients with signed determinant;
the integration volume uses the absolute determinant. Instead of forming
separate large gradients and subtracting, the new method first differences
the centered nodal increments:

    (u_i-u_0) - (v_i-v_0)

This preserves a small affine gradient of one field when the other is a
huge constant, even though pointwise floating-point error values might
all round to the same huge constant. A diagonally scaled Cholesky Gram
norm of the conductivity tensor avoids cancellation from expanding a
signed quadratic form. The existing SPD admission validates the tensor.
Scaled sums of squares avoid forming raw squared double-valued integrals.
Only the final cell/global norms are rounded to double.

The implementation uses long-double intermediate arithmetic, including
geometry and differences, and explicitly rejects malformed dimensions,
nonfinite nodal values, nonpositive/nonfinite weights, invalid SPD tensors,
and nonfinite or out-of-range output. On platforms with no wider long-double
exponent range, some extreme intermediate differences may be rejected even
when a final mathematical result is representable; the extreme opposite
constant-field test is conditional on a wider exponent range. Very small
norms below the binary64 rounding threshold may return zero. This finite
precision algorithm is not an interval certificate and does not provide
guaranteed relative accuracy for arbitrary near-degenerate meshes or
catastrophically ill-conditioned tensors.

## Reproducible independent checks

From repository root:

```sh
bash verification/p1_discrepancy_3d/run.sh /tmp/toxal-p1-discrepancy O2
bash verification/p1_discrepancy_3d/run.sh /tmp/toxal-p1-discrepancy-o1 O1
# Optional callback comparison/host timing:
TOXAL_BENCHMARK_P1=1 bash verification/p1_discrepancy_3d/run.sh /tmp/toxal-p1-benchmark O2
```

Each output directory must be new. The C++ checks include all 24 vertex
permutations and swapped fields, a pair with a huge common offset and a
small exact gradient, small finite norms, extreme tensor diagonal contrast,
unit-box affine integrals with 6/48/384 tetrahedra, geometric scaling, and
invalid input/output rejection. The independent Python Fraction oracle
uses exact rational arithmetic on the submitted binary64 inputs; it
solves Cartesian coefficients with Cramer's rule, integrates the full
consistent mass matrix term by term, evaluates the tensor quadratic form
without using the native Cholesky factor, and computes square roots at
100 decimal digits. The native driver emits actual finite double results
for all four local and global norms. It records generated inputs, native
CSV, exact reference CSV and comparison summary.

The original callback control at a tetrahedron of side 0.5 with constant
nodal and exact callback value 1e308 returned an overflow on this host;
the new same-field discrete method returned exactly zero. This is an
observed extreme-range difference across two separate APIs, not a claim
that the existing solver was inaccurate on ordinary fields. No existing
error norm or PDE solver is modified.

The optional benchmark compares both methods on a shared affine field and
a structured unit box, for 48 through 10,368 tetrahedra, alternating order
and using the median of five runs. It includes full mesh validation and
result allocation costs. Host timings are not a proof of a universal
speedup; the two APIs have different scope and outputs.

## Recorded results on native GNU C++ 14.2 / Linux binary80 working arithmetic

The final scoped O2 run passed all nine native unit tests. The exact rational
oracle tested 156 admitted tetra cases, with 1,248 local/global norm
comparisons and four rejected controls. Maximum relative discrepancies were
9.640534e-17 (L2), 9.854138e-17 (weighted L2), 9.991762e-17 (gradient L2),
and 1.207674e-16 (conductivity energy). These are observations of the declared
finite test matrix, not error bounds on future inputs. Three actual source
mutants were rejected by the independent oracle:

- missing consistent mass cross terms: first vertex-order case, L2 output;
- computing gradient increments only after subtracting huge error offsets:
  first huge-offset case, gradient output;
- dropping the off-diagonal xy conductivity coupling: first vertex-order
  case, conductivity energy output.

Run these on an existing scoped build (objects produced by run.sh):
```sh
python3 verification/p1_discrepancy_3d/mutations.py /tmp/toxal-p1-discrepancy /tmp/toxal-p1-mutants
```

The final O2 callback comparison gave identical analytic norms (L2=1,
gradient L2=3) on 48, 384, 3,072 and 10,368 cells, with callback differences
under 3e-15. Median elapsed times (callback / new API, ms) on the shared
test host were 0.221/0.380, 7.776/2.047, 19.206/13.914 and 168.653/147.677.
An earlier explored scaled accumulation using software long-double FMA was
slower (e.g. 209.070 ms at 10,368 cells), despite matching the oracle;
it was replaced by ordinary long-double scaled ratio arithmetic, which
retained the same native CSV results. These timing observations include
shared-host contention; the smallest case was slower, and no portable
speedup claim is made. The benchmark reports raw times for each run.

The inherited geometry, conductivity, and callback error-norm sources were
unchanged across all 20 separately published G6 feature branches inspected
at the time of development. The new source and test were registered once
each in the core and aggregate test CMake targets. Full application and
aggregate regression remain the integrated release's task.
