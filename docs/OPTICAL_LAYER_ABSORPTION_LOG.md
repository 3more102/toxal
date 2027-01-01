# Positive analytic layer absorption in passive scalar optical stacks

This opt-in normal-incidence API calculates each layer's absorbed fraction
of incident normal power and its natural logarithm. The earlier stable
log-stack API provides global R and T; per-layer absorption is computed
independently as a positive field integral, not from subtracting almost
equal interface fluxes. This matters for weak loss and for loss buried
behind an opaque layer. It also returns a separate energy ledger
1-R-T-sum(A), not a forced-zero reconstruction.

For width u=k0*d and n=a+i*b, use the midpoint E and dimensionless
derivative D. At coordinate z from the midpoint,
E(z)=E_c cos(n z)+(D_c/n) sin(n z).
The cosine is even and sine is odd, so the integrated cross term
vanishes exactly. The positive moments over [-u/2,u/2] are
u/2 [sinhc(bu)+sinc(au)] and u/(2|n|²)[sinhc(bu)-sinc(au)].
Multiply the weighted sum by Im(n²)/n_incident=2ab/n_incident
to obtain incident-normal-power-normalized absorption.

The implementation constructs scaled midpoint and left states by
backward transfer from a normalized right state. It evaluates the
positive moments after factoring exp(-bu), and uses a factored
small-argument series for sinhc(x)-sinc(y), avoiding subtraction near
zero. In the physical midpoint amplitude, opacity's contribution is
cancelled algebraically against the moment scale:
2 log|g_center|+bu = 2 log|g_left|+2(log scale_half-log scale_full).
This permits enormous attenuation without constructing exponentially
growing phase amplitudes. A stable two-term log-add combines the moments.
A linear fraction may underflow, while log absorption remains finite;
exact zero width or Im(n²)=0 is explicitly represented by log=-infinity.

The same passive scalar nonmagnetic model and phase-resolution limits
as normal_incidence_log_stack apply. Invalid/range failures and an
unresolved energy ledger beyond 1e-8 throw; the ledger is a numerical
sanity check, not a rigorous interval error certificate. Work and storage
are linear in layer count. This is a finite optical mathematical
simulation, not material validation or a physical measurement.

Independent replay constructs unscaled complex characteristic matrices
and analytic midpoint field integrals with 100-digit arithmetic, checks
the independent energy sum, and additionally integrates representative
field profiles by arbitrary-precision quadrature. Requires mpmath.

```bash
verification/experiments/optical_layer_absorption_log/run.sh . /tmp/toxal-layer-absorption
```

Observed 84-stack replay: 1,484 independent layer rows, 1,132 positive
losses and 352 exact zeros. Thirteen positive losses underflowed in
linear power but retained finite log absorption. In 17 stacks positive
total absorption was not positive when computed by binary64 subtraction
1-R-T. Seven direct arbitrary-precision field quadratures independently
confirmed the analytic integrals. Maximum absolute log-absorption error
was 2.701e-11; linear-fraction error 3.968e-17; native energy-ledger
residual magnitude 5.552e-17. These are observed benchmark errors,
not universal numerical error bounds.
