# Continuous linear graded dielectric stack: second versus fourth order

This opt-in normal-incidence scalar passive dielectric solver represents
each graded segment by a continuous linear relative permittivity
epsilon(x) between supplied endpoints. Distinct segments can have
discontinuous interface values, handled at the exact declared
segment boundary. Both endpoint real parts are positive and imaginary
parts nonnegative.

In the dimensionless vacuum coordinate u=k0*x the field obeys
E''(u)+epsilon(u)E(u)=0. With state (E,E') the first-order generator
is linear in epsilon. A single exponential midpoint layer per cell
is second order. The two-exponential fourth-order commutator-free
Magnus formula, for a linear generator, is exactly equivalent to
two half-step constant-layer propagators evaluated at the effective
nodes 1/6 and 5/6 of the subcell. The generator average is
(a1 A(node1)+a2 A(node2)) for the Gauss nodes and CF4 weights;
linearity gives those effective nodes. Both lie inside the linear
profile, preserving dielectric passivity. The layer sequence is
passed through the earlier stable logarithmic optical stack solver
rather than multiplying unbounded transfer matrices.

Fixed discretizations expose method and number of subintervals.
A deterministic global dyadic refinement helper compares complex
reflection, logarithmic transmittance and wrapped transmission phase.
It requires two consecutive differences below the stated tolerances
to report a convergence estimate. The maximum subdivision and total
expanded-layer budget are explicit. If the budget is reached, return
the most recent result with BudgetLimit status and actual observed
differences. This is an observed convergence heuristic, **not a
rigorous interval or a posteriori bound**; extreme opacity and rounding
can dominate sufficiently fine profile approximation.

An independent continuous solution uses analytic Airy functions.
For a nonconstant linear segment epsilon(u)=a+beta*u, define
gamma^3=-beta and z=gamma*(u+a/beta). Then Ai(z), Bi(z) solve
the scalar Helmholtz equation; the unscaled state fundamental matrix
contains the derivatives gamma Ai'(z), gamma Bi'(z). Evaluate both
endpoints and form the backward transfer exactly in arbitrary
precision. Constant segments use the exact trigonometric transfer.
This reference is continuous, not a higher-resolution copy of
the native discretization. Requires mpmath.

The model is normal-incidence passive scalar nonmagnetic dielectric,
not general vector anisotropy, material validation, or physical
measurement. The earlier log-stack numerical domain applies.

```bash
verification/experiments/optical_graded_stack/run.sh . /tmp/toxal-graded-stack
```

Observed 160 native cases versus eight independent 120-digit
continuous Airy/constant references. Six nonconstant profiles had
observed midpoint order 1.9986--2.1086 and CF4 order 4.0003--4.1916
between32 and64 subdivisions. At equal64 effective sublayers
(midpoint64 versus CF4 32 subdivisions), the fourth-order maximum
response error was 9.51--6539.91 times smaller across those six
profiles. Nine refinement runs reported convergence estimates;
their worst actual reference error was 3.916e-10. Seven runs hit
the budget with worst reference error 8.620e-6 and were not reported
as converged. Constant profiles included an opaque case retaining
finite log(T). These are observed convergence/equal-cost results on
declared profiles, not universal speedups or rigorous error bounds.
