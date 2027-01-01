# Exact-moment affine Robin boundary operator for 3D P1 FEM

A P1 triangular face with affine nonnegative transfer h, affine ambient
temperature a and affine represented temperature u has the local weak
Robin terms

    M_ij = integral_F h N_i N_j dA
    b_i  = integral_F h a N_i dA
    r_i  = integral_F h (u-a) N_i dA
    Q    = integral_F h (u-a) dA
    G    = sqrt(integral_F h (u-a)^2 dA).

The native stationary 3D callback assembly uses a positive three-point
degree-two triangular rule. That rule is not exact for the cubic
integrands in M and b when h and the other represented fields are
affine. This separate, opt-in local operator and boundary assembler
integrates the polynomial exactly in real arithmetic, without replacing
the solver's current callback quadrature or historical measurements.

With barycentric coordinates N_i=lambda_i, triangle area A and
nonnegative multi-index alpha, the exact moment is

    integral_F lambda^alpha = 2 A prod(alpha_i!) / (|alpha|+2)!.

Thus for each cubic moment A * c_ijk / 60, c_ijk is the product of
factorials of repeated vertex indices. In particular, c=6 if all
three indices are equal, 2 if exactly two coincide, and 1 otherwise.
The local matrix follows by summing each h_k moment. The ambient load
and outward nodal heat use the corresponding exact signed products
of vertex data, and the net outward heat uses degree-two moments
A * (1 + delta_ij) / 12.

The implementation uses the existing native binary64 exact-product
limb accumulator for the **integer moment numerators**, with signed
positive and negative arrays canceled exactly before any geometric
scaling. Thus, for example, the residual numerator sums h_k u_j and
-h_k a_j as exact binary64 products with small integer multiplicity,
rather than subtracting separately rounded matrix-vector products.
The signed integer is converted to a nearest-even working significand
and exponent and combined with the independently computed positive
triangle area and denominator. This avoids both catastrophic
cancellation in signed loads and premature binary64 overflow of
unscaled numerator values. Nearest rounding is required.

For the nonnegative weighted gap norm, the three normalized
lambda_k-weighted P1 mass matrices are each SPD and Cholesky-factored
once. Weighted temperature differences are formed before applying
those Gram factors, and their norm is accumulated without subtracting
two large energies. All-zero h gives exactly zero matrix, load,
residual, total heat and gap. The mathematical matrix is positive
definite for a nonzero nonnegative h on a positive-area face, but no
claim is made that its rounded binary64 entries are a rigorous SPD
certificate under arbitrary extreme conditioning.

The boundary assembly validates the mesh via the existing exterior
face enumerator, accepts only unique actual exterior faces, preserves
caller face/vertex order in local matrices, and scatters outward heat
in global node order. The total gap is the Euclidean collection of
local gap norms; net heat and global nodal values use compensated
working-precision accumulation. Unselected faces are not assigned
conditions.

These are finite-element moment diagnostics, not physical measurements,
a thermal solution, a certified continuum error bound, or a guarantee
of relative accuracy for arbitrary geometry/cancellation across faces.
The geometric area, Gram factors and final conversions are
floating approximations, not an interval enclosure. Intermediate
long double is used; on narrow-range hosts some extreme values may be
rejected despite a representable real result. Finite output beyond the
binary64 range is rejected. Values beneath binary64 rounding resolution
may become zero. Invalid/nonfinite inputs, negative h, degenerate
geometry, duplicate/interior faces and non-nearest rounding fail closed.

## Reproduce

```sh
bash verification/affine_robin_3d/run.sh /tmp/toxal-robin-o2 O2
bash verification/affine_robin_3d/run.sh /tmp/toxal-robin-o1 O1
python3 verification/affine_robin_3d/mutations.py /tmp/toxal-robin-o2 /tmp/toxal-robin-mutants
```

New output paths are required. The native tests cover analytic cubic
moments, the actual existing degree-two and positive degree-four rules,
constant Robin matrix and flux, all face permutations, local SPD
principal minors, enormous temperature offsets and transfer scales,
actual cube exterior assembly, invalid inputs, a measured cancellation
regression and rejection of non-nearest rounding.

The independent Python oracle expands affine h, ambient and temperature
into r,s monomials with exact rational coefficients derived from submitted
binary64 values, integrates each monomial on the reference triangle
using factorial moments, computes the independent Cartesian area and
square roots with 110 decimal digits, and compares all 18 actual
native face outputs (area, nine matrix entries, three loads, three
outward nodal heats, net and gap). The CSV case data and output,
exact reference and summary are retained.

The boundary driver first runs the actual existing degree-two and
degree-four quadrature rules for the unit right triangle h=lambda_0.
For M_00 the degree-two result was 0.050925925925925902, the new
exact-moment value 0.050000000000000003, and degree-four value
0.049999999999999864. The degree-two relative error was +1.85185%.
Then it assembles the boundary operator on an actual conforming
unit box with h=u=1+x, ambient=0. The analytic net is 43/3 and
weighted gap sqrt(24). The driver checks nodal-sum conservation
and emits scientific CSV separately from host-dependent runtime.

## Recorded actual numerical refinement

The first long-double matrix-vector implementation failed the
independent signed-load check on case sweep79: the exact reference
ambient_load[1] was 5.6693431435847567248e212, but computing rounded
matrix entries first then multiplying the large mixed-sign ambient
values gave 5.7072474531799853e212, a relative error of 0.00668584.
The final exact dyadic numerator returned 5.6693431435847569e212
(relative error 3.09018e-17), with the same input and unchanged oracle
tolerance. That case is retained in a dedicated native regression.
This is a measured failure of an explored algorithm followed by a
correction, not a flaw attributed to the original solver.

Final scoped native O2 passed eight focused tests. The independent
reference validated 132 admitted cases, 2,376 numerical comparisons
and three invalid/overflow controls; maximum observed relative
discrepancy was 1.345834e-16. Four actual source mutants were rejected:
the earlier rounded-matrix signed accumulation at the observed
sweep79 failure, incorrect cubic factorial, incorrect net moment
denominator, and missing gap cross-basis terms.

Native boundary integration on 6, 48, 384, 3,072 and 10,368
tetrahedra (12, 48, 192, 768 and 1,728 selected exterior faces)
matched analytic net 14.333333333333334 and gap 4.8989794855663558
to within 2e-15 in recorded output, with nodal heat summation
agreement. At the largest mesh the recorded host time was 51.8 ms;
the measurement includes topology checks and assembly, not a
general speed claim. The actual cubic quadrature distinction,
manufactured boundary science and comparison summary are committed
as reproducible outputs.

The new implementation and test are registered once each in the
actual core/aggregate CMake targets and compile with configured
warnings enabled. Relevant inherited mesh, quadrature and exact-product
blobs were unchanged across all 20 inspected isolated G6 feature
branches. Full aggregate integration regression is separate from the
scoped numerical gate. The previously published G5 RC is the exact
base; no existing solver, matrix policy or quadrature default was changed.
