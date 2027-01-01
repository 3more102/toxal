# Log-domain mixed coherent / incoherent optical intensity transport

This opt-in normal-incidence finite model links coherent passive scalar
optical sections and phase-randomized bulk intensity propagation. A
coherent section has real positive exterior indices (empty layers
means a sharp dielectric interface); an incoherent bulk section has
a matching real index and an independently declared nonnegative
dimensionless Beer-Lambert optical depth. Neighboring ports must
match exactly. No phase interference is retained across the specified
section boundaries, and no material optical depth is inferred from
complex permittivity. This models declared incoherent intensity
exchange, not dielectric coherence across the entire stack.

Represent each directional response by log R, log T, log A. Obtain
coherent block absorption via the positive per-layer field integral
and log-sum. A bare lossless interface uses a scale-aware Fresnel
formula so extremely small T remains finite in log space. A bulk
attenuator has logT=-optical_depth, exactly zero R, and
logA=log(1-exp(logT)) evaluated with stable expm1/log1p.

For serial intensity scatterers A and B, the internal multiple-
reflection denominator is D=1-R_AR R_BL. If the two reflections round
to one, naive subtraction can report a false singularity. Instead
use Q=T+A (non-reflected fraction) and the identity
D=Q_AR+R_AR Q_BL. The log-sum-exp form preserves finite positive
leakage. Directional transmission T_L=T_AL T_BL/D;
reflection R_L=R_AL+T_AL T_AR R_BL/D; absorption
A_L=A_AL+T_AL(A_BL+R_BL A_AR)/D. Reverse formulas follow by
exchanging sections and directions. All products and nonnegative sums
are evaluated in the log domain. Independent absorption is accumulated
as its own positive path sum, not assigned from 1-R-T.
The model's numerical probability ledger is checked at each section
and composition; failures throw. Linear tiny probabilities may
underflow; structural zero has log=-infinity.

Independent replay solves all incident forward/backward intensities
simultaneously using arbitrary-precision linear equations, not the
same adding recursion. Coherent local sections are computed by direct
unscaled characteristic matrices. Extreme-contrast interface cavities
use 500 digits to resolve complements near 1e-300; remaining cases
use 120 digits. This is an ideal finite scalar numerical model with
explicit phase-randomization assumption, not an experimental material
validation, continuum accuracy proof, or universal error bound.

```bash
verification/experiments/optical_incoherent_transport/run.sh . /tmp/toxal-incoherent
```

Observed 79-case replay and 158 independent global intensity equation
solves, including 23 extreme-contrast cavities and 32 directional
linear-transmission underflows with finite logarithms. In particular
the declared model includes interfaces 1e-150 -> 1e150 -> 1e-150:
binary64 reflectances round to one but the non-reflected complement
retains a finite multiple-reflection denominator. Maximum observed
absolute log-probability error 1.131e-12, linear probability error
6.934e-17, native log-energy ledger residual 5.085e-17, log transmission
reciprocity discrepancy zero. These are finite-model benchmark
observations, not universal error bounds.
