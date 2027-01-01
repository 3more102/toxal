# Nonlinear passive graph continuous-time reconstruction residual audit

The existing nonlinear schedule proves enclosures for represented **backward-Euler algebraic roots**; that is not a certificate of continuous-time trajectory accuracy. This additive diagnostic accepts fixed positive node capacities C_i, piecewise constant passive threshold-sink graph coefficients and forcing, and supplied binary64 endpoint fields. The candidate state v(t) is the piecewise-linear function joining those endpoints. The declared continuous ODE is

 C_i x_i' + sum_j g_ij(x_i-x_j) + s_i x_i + h_i max(x_i-τ_i,0) = q_i,

with nonnegative weights/sink coefficients. The reconstruction residual in normalized units is R_i = v_i' + F_i(v)/C_i - q_i/C_i. At the index of a maximum absolute component of x-v, monotonicity of the passive graph implies the upper Dini derivative of the infinity-norm error is bounded by max_i |R_i|. Hence in exact arithmetic the initial error plus integral of that normalized residual rate bounds error throughout the represented time domain. This argument applies to finite graph models with fixed declared capacities and piecewise constant passive coefficients; it does not quantify spatial/model/input errors.

Within each supplied interval each threshold can cross the affine reconstruction at most once. Breakpoints split the residual rows into affine segments, so max_i |R_i| is convex on each segment. Integrating its linear endpoint chords gives a conservative trapezoidal integral upper estimate in exact arithmetic, usually tighter than interval supremum times duration. The implementation evaluates breakpoints, candidate residuals and sums in normal long-double arithmetic, **without** outward rounding, so the returned values are numerical estimates of the mathematical bound, not rigorous interval certificates. Range or work budget failure returns no partial estimate. No physical, continuum-space, clinical, laboratory or fabricated-device claim.

Input: fixed positive capacity, positive durations, finite endpoints and source, nonnegative baseline/activated sinks and edge conductance. Fields may be signed. The diagnostic permits changing declared graph/forcing coefficients across time intervals but not implicit capacity jumps. The initial-error field is supplied by the caller. Complexity per interval O(n log n + (n+edges) × (number of hinge breakpoints+2)); at most n+2 rate evaluations. Work count covers 2n+edges operations per evaluation as an explicit abstract ledger, not floating operations.

Reproduce actual native discrete trajectories and independent numerical replay:

```bash
bash verification/experiments/nonlinear_graph_time_residual/run.sh . /tmp/time-residual-O2 O2
bash verification/experiments/nonlinear_graph_time_residual/run.sh . /tmp/time-residual-O1 O1
```

The oracle treats exact binary64 inputs as rational numbers, independently enumerates all threshold breakpoints and reconstructs every residual chord bound. It also solves the declared ODE with two independent adaptive integrator methods (SciPy DOP853 and RK45, tight tolerances), carries states between piecewise constant intervals, and evaluates error on 65 sample times per interval. These sampled references check the finite experiment; sampling and floating solvers do not prove a universal continuous bound. Native implicit trajectory and continuous diagnostic remain distinct.
