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
measurement, manufacturing or hardware performance. For reflection, the integrator
now uses the represented complex amplitude to recover the log when the
ordinary reflected power is subnormal or zero. This retains weak reflected
channels without claiming that a zero, unrepresentable amplitude can be
reconstructed. Transmitted and positive layer-absorbed logs retain
underflowed values. Underlying layer-solver phase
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

## Weak reflection and spectral moments

For identical real unit-index exterior media and a lossless film of index
n, thickness d and inverse vacuum wavelength k, the exact reflected
fraction is

    R(k) = (n²-1)² sin²(delta) / (4 n² + (n²-1)² sin²(delta))
    delta = 2 pi n k d.

In the ultrathin limit R(k) = pi² (n²-1)² d² k² + O((kd)^4).
Its positive spectral power can underflow binary64 even while the reflected
complex amplitude and log power remain representable. The quadrature must
not interpret this as an identically zero channel. In that range it now
forms log power as twice the logarithm of the represented complex amplitude
magnitude. Normal reflected-power values follow the unchanged previous
path. It does not recover reflection when the underlying amplitude itself
has rounded to zero or lost resolution.

A synthetic independent analytic replay on 2027-01-02 uses 512 ultrathin
lossless-film cases spanning index, thickness, inverse wavelength and
piecewise-linear source density. All phases have magnitude under 1e-90,
so the relative next-order correction is below the tested floating-point
tolerances. Exact rational spectral density moments give the analytic
log reflected fraction and conditional centroid. The previous solver
lost 272 finite logs and centroids, with maximum absolute finite log
error 0.04435 and relative finite centroid error 0.03344. The candidate
retains all 512 logs/centroids, with maximum absolute log error 2.28e-13
and relative centroid error 5.16e-16. All 180 previously normal reflected
power cases remain byte-identical. Candidate -O0 and -O2 outputs agree
byte-for-byte. These are controlled numerical comparisons, not measured
reflectance, universal error bounds or a claim of arbitrary amplitude
resolution.

Reproduce (C++20 and Python 3 standard library), from the repository root:

```sh
mkdir -p /tmp/toxal-spectral-check
g++ -std=c++20 -O2 -Iinclude src/physics/optical_spectral_band.cpp src/physics/optical_log_stack.cpp src/physics/optical_layer_absorption_log.cpp tests/verification/spectral_log_reflection_probe.cpp -o /tmp/toxal-spectral-check/O2
g++ -std=c++20 -O0 -Iinclude src/physics/optical_spectral_band.cpp src/physics/optical_log_stack.cpp src/physics/optical_layer_absorption_log.cpp tests/verification/spectral_log_reflection_probe.cpp -o /tmp/toxal-spectral-check/O0
python3 tests/verification/spectral_log_reflection_oracle.py /tmp/toxal-spectral-check/results /tmp/toxal-spectral-check/O2 /tmp/toxal-spectral-check/O0
```

The script writes raw inputs, outputs and scientific CSV comparisons.
An optional baseline executable can precede the two candidate binaries.
