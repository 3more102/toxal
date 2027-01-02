# Range-safe P1 triangle error norms

`compute_error_norms_2d` measures L2, H1-seminorm and H1 errors of a
finite nodal P1 field against a callback value and gradient, using the
existing 5x5 Duffy/Gauss quadrature on each admitted triangle.

The implementation now evaluates the numerical value residual and
gradient from nodal differences relative to one cell vertex. A constant
temperature offset has exactly zero P1 gradient; for a value callback the
residual is formed before re-adding the common offset. This avoids
unnecessary cancellation in barycentric sums and differentiation.

Each residual component is multiplied by the square root of its positive
quadrature weight (factored before multiplication), then accumulated in
a scale-and-sum-of-squares norm rather than by squaring an unweighted
binary64 error. H1 combines the two norm magnitudes using hypot. The
admitted mesh geometry and quadrature order are unchanged. Results are
still binary64; true out-of-range norms fail explicitly. Intermediate
geometry, interpolation differences and weighted products use extended
precision where supplied by the compiler. Platforms with narrower
long-double range can still reject an unrepresentable intermediate.
A genuinely sub-binary64 final norm can round to zero; this is not a
general correctly rounded or interval-certified integral.

## Independent native verification

An exact constant error 1e-200 on the half-unit triangle previously
returned L2=0 instead of approximately 7.071e-201. Error 1e200 previously
threw despite a representable L2 norm of approximately 7.071e199.
An exactly constant 1e150 field on a skew triangle previously reported
spurious L2 and gradient errors around 1e134; both are now exactly zero.

The independent reference uses exact rational values for the binary64
coordinates, coefficients and constant callback. On a triangle of area A,
with nodal value errors v_i, the analytic formulas are

    L2² = (A/6) (sum_i v_i² + sum_{i<j} v_i v_j)
    H1_semi² = A ||gradient||²
    H1² = L2² + H1_semi².

The gradient is calculated independently from the exact rational two-by-two
affine interpolation system and final square roots use 100-digit decimal
arithmetic. The 942 synthetic triangle cases span ordinary affine fields,
huge/tiny amplitudes and coordinates, signed offsets, orientation changes,
and deliberately unrepresentable true norms. In the native Linux/GCC replay:

- 48 genuinely unrepresentable cases correctly fail in both versions.
- The previous implementation also fails 292 representable cases, loses
  596 nonzero scalar norm components, and reports 87 spurious nonzero
  results where the analytic rounded norm is zero.
- The new implementation accepts all 894 representable cases, loses no
  nonzero component, and reports no spurious nonzero zero-norm case.
  The maximum observed relative error for normal finite components is
  2.60e-15; all subnormal cases meet the two-ULP test. The -O0 and -O2
  candidate results are byte-identical.

The existing native manufactured-solution convergence tests still pass.
These tests concern a finite admitted P1 model and analytic norm reference,
not new mesh eligibility, physical measurements, or a convergence proof
for arbitrary nonpolynomial callbacks.

Reproducible independent oracle (C++20 and Python 3 standard library),
from the repository root:

```sh
mkdir -p /tmp/toxal-norm2d-check
g++ -std=c++20 -O2 -Iinclude src/fem/error_norms_2d.cpp src/fem/mesh2d.cpp tests/verification/p1_error_norm2d_probe.cpp -o /tmp/toxal-norm2d-check/O2
g++ -std=c++20 -O0 -Iinclude src/fem/error_norms_2d.cpp src/fem/mesh2d.cpp tests/verification/p1_error_norm2d_probe.cpp -o /tmp/toxal-norm2d-check/O0
python3 tests/verification/p1_error_norm2d_oracle.py /tmp/toxal-norm2d-check/results /tmp/toxal-norm2d-check/O2 /tmp/toxal-norm2d-check/O0
```

The script emits raw inputs, native responses, scientific CSV and summaries.
A prior baseline executable may precede the two candidate binaries.
