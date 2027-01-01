# Stable complex Bloch log response for passive scalar periodic cells

The existing real dielectric Bloch API is retained unchanged. This
separate finite-cell solver accepts complex passive scalar isotropic
nonmagnetic refractive indices, including lossy layers. Its
dimensionless Floquet multiplier solves lambda+1/lambda=2D, where D is
the complex half trace of the determinant-one cell transfer matrix.
For lossy cells the returned attenuation and principal phase are the
decaying multiplier's values; they are not a real lossless band diagram
or group-velocity classification.

In the derivative-state backward transfer, factor exp(i*delta) out
of every layer matrix (delta=k0*n*d). The scaled entries use bounded
exp(2i*delta) and a cancellation-safe exprel for small index/phase.
Normalize the running 2x2 product after every layer and accumulate
its logarithmic magnitude and removed phase separately. This permits
complex log|D| and phase even where direct characteristic matrices
or their trace overflow ordinary binary64.

For large |D|, form w=1/D in the log domain and compute the larger
root as D*(1+sqrt(1-w²)); the decaying root is its reciprocal.
Thus the attenuation per period is log|D|+log|factor| and multiplier
phase is -arg(D)-arg(factor), without ever constructing huge D.
For moderate trace use complex acosh(D) on the principal branch
(positive real part). Lossless cells yield neutral folded phase or a
decaying real signed multiplier, with explicit edge-neighborhood
abstention instead of inventing a branch.

A propagated component-wise roundoff diagnostic and accumulated phase
diagnostic screen trace relative reliability; they are conservative
heuristics, **not interval-certified bounds**. Poor trace resolution,
lossless band edges, and weak-loss multiplier ambiguity yield explicit
status and no branch fields. The solver rejects invalid passive
models and a real individual layer phase above 1e8 radians. This is a
finite scalar numerical solver, neither a continuum/physical measurement
nor a universal accuracy certificate.

The independent replay uses 100-digit arbitrary-exponent unscaled E/H
characteristic matrices and direct complex acosh/reference roots.
It checks accepted log-discriminant/branch responses, records
abstentions, and reports cases where trace is unrepresentable but
the multiplier log remains finite. Requires mpmath.

```bash
verification/experiments/optical_complex_bloch_log/run.sh . /tmp/toxal-complex-bloch
```

Observed 126-case benchmark: 101 decaying responses, six neutral
folded responses, 11 lossless edge abstentions, five unresolved
multiplier branches and three unresolved traces. Nine accepted decaying
multipliers retained finite attenuation despite half-trace magnitude
beyond binary64 representability. Maximum observed absolute errors
versus the independent 100-digit direct matrix/root reference:
log|D| 1.062e-11, discriminant phase 1.787e-13 rad, attenuation per
cell 1.232e-11, multiplier phase 2.077e-12 rad. Explicit abstentions
are preserved. These are observed finite-model results, not universal
error bounds or complete complex-band classification.
