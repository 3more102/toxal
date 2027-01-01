# Passive spectral band moments (G8T19)

The normal-incidence nondispersive scalar dielectric stack API integrates a
nonnegative piecewise-linear incident spectral density in vacuum inverse
wavelength (k=1/\lambda) (cycles/m). It is not density per wavelength or
frequency without a change-of-variable Jacobian. The supplied density can be
scaled by any positive constant, and is normalized by its exact piecewise
trapezoid area in extended-precision log arithmetic.

This interface returns each reflected, transmitted and layer-absorbed power
fraction, its logarithm, and the conditional spectral mean
(\bar{k}_i=\int k S(k)P_i(k)dk/\int S(k)P_i(k)dk).
The centroid is undefined (NaN) for a zero channel, not reconstructed from
an underflowed positive fraction. Layer absorption uses the existing positive
analytical field integral, rather than subtracting R and T.

Each nonzero source segment is initially subdivided until its modeled
phase-span bound (2\pi \Delta k\sum_j |n_j|d_j) meets the configured limit.
An 8/16 positive Gauss-Legendre comparison independently estimates errors of
all zeroth and first moments. Refinement targets the largest contribution to
global relative moment error. A too-small budget for complete initial
coverage is rejected; an exhausted adaptive budget returns BudgetLimit.
A ConvergenceEstimate is **not** a rigorous enclosure or guarantee against
an unresolved narrow high-Q feature. Compare progressively smaller initial
phase spans and tolerances when such features are plausible.

The result exposes unforced total-power residual, actual node solves and
initial/final panel counts. It never draws a dense interpolated curve or
interprets a budget-limited estimate as converged.

Scope: finite, planar, coherent, passive, isotropic, nonmagnetic model with
fixed material indices across the band and positive real exterior indices.
No dispersive interpolation, angular integration, incoherent random layers,
measurement, manufacturing or hardware performance. Reflection is subject
to the existing binary64 reflected-power range; transmitted and positive
layer-absorbed logs retain underflowed values. Underlying layer-solver phase
and finite-range restrictions remain in force.

## Reproduction and observed reference results

Run `bash verification/experiments/optical_spectral_band/run.sh . OUT`.
The native driver contains 12 declared spectral models with three quadrature
configurations each, including zero source segments, source scale factors
1e±200, lossless/weakly lossy/multilayer stacks, and opaque absorption.
An independent 65-digit direct E/H matrix method evaluates 24/36 point fixed
Gaussian rules over independent partitions; those references agree in every
positive moment to relative error 1.22e-15 or better.
In one native replay, 30/36 integrations report convergence estimates, six
report depth-limit status, and 102 channel moments are positive, including
six underflowed fractions. For converged integrations, maximum absolute log
fraction error is 8.76e-13, maximum linear fraction error 7.33e-17, maximum
relative spectral centroid error 9.04e-16. The budget-limited cases are not
promoted (observed maximum log error 8.20e-9 on this data).
Maximum observed native node count is 696; 23 initial and 26 final panels.
The opaque example returns a finite transmission log near -12568.82 and a
conditional mean near 1.000113e6 cycles/m despite zero binary64 transmission.
These are reproducible finite-model numerical comparisons, not experiment
or general quadrature guarantees.
