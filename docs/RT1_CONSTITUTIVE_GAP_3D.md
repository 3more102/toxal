# Anisotropic RT1 constitutive-gap norm on tetrahedral P1 fields

The existing RT1 flux reconstruction stores vertex fluxes and affine
cell source, and checks shared normal traces and divergence against
its supplied data. The scalar RT0 equilibration module measures a
constitutive gap for a separate RT0 reconstruction. This opt-in
diagnostic integrates the constitutive gap of the **actual stored RT1
quadratic field** for cellwise constant symmetric positive-definite
conductivity K and represented nodal P1 field u:

    eta_K = sqrt(integral_K (q_RT1 + K grad u)^T K^-1 (q_RT1 + K grad u) dV)
    eta = sqrt(sum_K eta_K^2)

For SI heat conduction the gap has units sqrt(W K). The returned
per-cell norms follow original mesh numbering; maximum cell and global
norms are reported separately. The function does not reconstruct flux,
infer or validate boundary data, verify global compatibility, or
certify continuum error. **A constitutive gap is not a hypercircle
error bound unless independently established exact admissibility and
the relevant mathematical assumptions hold.** A small gap alone cannot
certify those assumptions. In particular, the input may be deliberately
incompatible; the routine simply evaluates its finite polynomial.

## Exact polynomial integration

Let lambda_i be barycentric coordinates, x_i vertex positions, f_i
affine source values, q_i stored vertex fluxes and g the constant P1
gradient. The RT1 expression in the existing native evaluator is

    q_RT1(lambda) = sum_i lambda_i q_i
         + 1/4 [(sum_i lambda_i x_i)(sum_j lambda_j f_j)
                - sum_i lambda_i x_i f_i].

Using sum lambda_i = 1, the bracket equals
minus sum_(i<j) lambda_i lambda_j (x_i-x_j)(f_i-f_j).
Consequently the ten degree-two Bernstein coefficients of
r=q_RT1+K g are

    b_ii = q_i + K g
    b_ij = (b_ii+b_jj)/2 - (x_i-x_j)(f_i-f_j)/8    (i<j).

The basis functions are B_ii=lambda_i² and B_ij=2 lambda_i lambda_j,
respectively. With alpha,beta the corresponding integer degree-two
multi-indices and c=1 for vertex,2 for edge coefficients, the normalized
Gram matrix is

    M_ab = c_a c_b prod_i (alpha_i+beta_i)! / 840.

This follows from simplex monomial integration:
integral_K lambda^gamma = 6 V prod_i gamma_i! / (|gamma|+3)!.
The matrix is fixed SPD and is Cholesky-factored once. Conductivity is
admitted by the existing tensor SPD validator. Writing K=D R D where
D=sqrt(diag K), R=L L^T, apply L^-1 D^-1 to each flux coefficient,
and apply the Bernstein Gram Cholesky transpose. The norm of all
transformed entries times sqrt(V) is the gap. This Gram construction
avoids expanding a signed quadratic integral that might become
negative through floating cancellation. It neither samples the flux
at arbitrary points nor approximates a degree-four integral.

The centered temperature increments and pairwise differences of
coordinates/source avoid cancellation from huge uniform offsets.
Scaled sums of squares avoid forming squared integrals in binary64.
The implementation uses long-double work arithmetic, validates input
sizes, exact cell vertex order, finite data, mesh geometry and SPD
tensor, and fails closed for nonfinite or out-of-double-range results.
On platforms with no wider long-double exponent range some intermediate
extreme cases may be rejected; subnormal outputs may round to zero.
This is not an interval certificate and does not establish an error
bound for arbitrary near-singular geometry/materials. The measured
accuracy below applies only to the declared test matrix.

## Reproduce

```sh
bash verification/rt1_gap_3d/run.sh /tmp/toxal-rt1-gap-o2 O2
bash verification/rt1_gap_3d/run.sh /tmp/toxal-rt1-gap-o1 O1
python3 verification/rt1_gap_3d/mutations.py /tmp/toxal-rt1-gap-o2 /tmp/toxal-rt1-gap-mutants
```

Use new output directories. The native tests exercise exact unit
tetra polynomial integration, zero constitutive gap, anisotropic inverse
conductivity, all vertex permutations, geometric scaling, huge uniform
temperature/source offsets, extreme diagonal contrasts, malformed inputs
and unrepresentable output. Existing RT1 reconstruction tests run in
the same native executable. The independent Python oracle works with
the exact rational values of submitted binary64 data; it uses Cramer's
rule for Cartesian gradients and conductivity inverse, expands the
original RT1 expression into monomials in r,s,t (not the native Bernstein
representation), integrates each degree-zero-through-four term exactly
and takes 110-decimal-digit square roots. Each native case reports all
three norm fields and independent comparisons in CSV.

The reconstruction driver creates actual conforming structured meshes with
alternating orientations and supplies shared normal traces of
q=(x²,xy,xz), source 4x, P1 temperature u=x, conductivity diag(2,3,5).
It reconstructs the RT1 field using the existing native implementation,
requires its floating audit to pass, and checks the global gap against
both an analytic box integral and independent 5³ Duffy quadrature of the
existing RT1 evaluator. For this example the analytic squared gap is
1/10 + 2/3 + 2 + 1/27 + 1/45. The driver logs actual geometry size,
trace/divergence/balance diagnostics, gap values and host-dependent
runtime. The timing comparison is not strictly like-for-like: the
Bernstein routine additionally validates mesh/input and returns per-cell
and maximum diagnostics. It is not a universal speedup claim.

This work uses the exact G5 integrated release candidate with the
existing RT1 module. Some separate G6 feature branches have older
scoped parents missing RT1; integration must preserve that dependency.
No existing RT1 reconstruction, original scalar RT0 result, solver,
or historical data is altered.

## Recorded native results

GNU C++ 14.2/Linux, binary80 intermediate arithmetic. All 8 new gap
tests and 3 inherited RT1 tests passed. The independent exact oracle
validated 130 admitted cases with 390 norm comparisons and four
invalid/overflow rejection controls. Maximum observed relative error
was 1.224163e-16. All three deliberately modified native implementations
were rejected on the first permutation case: omitting the quadratic
RT1 source correction, ignoring inverse material weighting, and
discarding cross-basis mass contributions. These are injected faults,
not attributed to the accepted implementation.

The actual reconstructed box field was measured on 6, 48, 384 and
3,072 cells (18, 120, 864, 6,528 faces). Each global norm was exactly
1.6810490551812953 in recorded binary64 output, matching the analytic
integral; the independent Duffy quadrature was 1.681049055181296.
The largest floating reconstruction diagnostics across these cases were
7.129e-18 (cell balance), 3.109e-15 (divergence) and 7.850e-17 (normal
trace). These small residuals are sampled floating audits, not exact
admissibility evidence.

On that shared host the 6/48/384/3,072-cell Bernstein diagnostic took
0.018/0.108/2.773/8.008 ms, while the scoped quadrature comparison took
0.166/5.534/61.149/116.015 ms. At 3,072 cells this was approximately
14.5x shorter in that one measurement, with different validation/output
scope, and not a general performance guarantee. Raw datasets and
host-dependent timings are produced by the replay commands.

Both new translation units are registered once in the actual CMake
core and aggregate unit-test targets, and compiled with the configured
warning flags. Full integrated application regression is separate from
this scoped native numerical gate.
