# Local pseudo-arclength trace of normalized scalar Kerr Helmholtz

A distinct extension to the existing fixed-fraction adaptive Newton
solver. Uses the same passive positive-real linear permittivity,
nonnegative effective Kerr coefficient, exact cubic P1 residual and
physical-normalization limits. The effective coefficient absorbs an
unspecified normalization; this is a generic mathematical scalar model,
not a high-field material or physical device calculation.

`trace_kerr_helmholtz_branch_1d` starts at the existing linear solution
at fraction lambda=0. It computes the exact weak residual coefficient
derivative by cubic quadrature. The normalized metric is
`<dE,dE>/N + dlambda²` (real inner product for complex fields).
The bordered tangent solves the analytic real Jacobian plus parameter
column with previous tangent orientation constraint, then normalizes.
Predictor x+ds*t; corrector solves F(x)=0 and
`<t,x-x_pred>_metric=0`. Newton uses full augmented dense scaled
partial-pivot LU, *not* a Schur reduction that assumes the unbordered
Jacobian invertible. Line search and correction distance<=ds impose
locality. Failed predictor/corrector attempts halve step; accepted
points adapt step within limits. Field, constitutive shift, lambda
in [0,1], point/attempt and finite arithmetic guards remain explicit.
At the boundary returns last accepted point; not exact lambda=1 unless
a trace point happens to reach it. No automatic fixed-target/branch
switch policy.

At each accepted point: actual residual, metric unit tangent, tangent
equation defect, corrector arc defect, predictor correction distance,
step and scaled partial pivot. Optional numerical augmented infinity
condition estimate uses actual LU solves for every basis vector, not
merely a pivot proxy; condition uses residual-row and RMS field-column
scaling, so not invariant to scaling. `accepted_arclength` is the
predictor step, not exact integrated curve length. Algorithm intentionally
bounded to 129 nodes (dense O(N^3) arithmetic, O(N^2) storage); not a
scalable general continuation solver. At singular augmented Jacobian,
insufficient locality or any bound, stops explicitly without advertising
a failed point as accepted. No theorem guaranteeing arbitrary fold
crossing, all branches, uniqueness or stability.

A synthetic scalar high-linear-contrast slab shows two sampled
parameter-tangent sign reversals on each of five FEM resolutions.
Independent SciPy 5-point Wirtinger assembly and nonlinear corrector,
independent coordinate parameterization locate the local extrema.
At a fixed normalized fraction, three distinct nearby mathematical
roots are also confirmed via independent continuum ODE shooting.
The illustrative parameters are not claimed to correspond to any actual
material or physically admissible intensity. Mathematical multiplicity
does not establish physical bistability, time dynamics, stability,
hysteresis, fabrication, real-world performance or experimental proof.

Native scoped tests exercise regular tracing, both local reversals,
actual tangent/condition, explicit stopping and bounded dense input.
Run the independent driver and oracle in the dedicated verification
folder; raw states, tangents, attempted steps and CPU observations
are reproducible, timing is excluded from exact numerical comparison.
