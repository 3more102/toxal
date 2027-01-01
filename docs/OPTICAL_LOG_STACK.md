# Log-domain passive optical multilayer transmission

This opt-in API retains natural log of transmitted normal power and principal
transmission phase when ordinary binary64 power underflows. It is separate
from the existing normal-incidence API and does not change its behavior.

For a declared normal-incidence scalar isotropic nonmagnetic layer, use the
backward E/H derivative state. Factoring exp(i delta) out of its transfer
matrix gives bounded exp(2i delta) for passive index, including arbitrarily
opaque layers within represented arithmetic. The removable near-zero-index
limit uses exprel(z)=(exp(z)-1)/z, evaluated by a small-argument series.
Normalize each state and accumulate logarithmic positive magnitude separately
from phase. At the entrance, log|t| = log(2)-log_norm-log|E+H/n_i|;
log(T)=2log|t|+log(n_exit)-log(n_incident). No reconstruction from an
underflowed transmission amplitude or power is required.

The returned phase is principal tangential electric field phase; log(T) is
natural log, not decibels. Linear T can still underflow and is explicitly
reported as zero. The phase bound of 1e8 radians per real layer is a
numerical resolution policy, not rigorous error certification. Invalid
passive indices, active layers, unrepresentable results, and a failed
passive power check throw. Lossless, highly resonant and near-cancellation
cases are not universally certified. Exact zero index remains unsupported.
Wide arithmetic is platform dependent.

Independent reproducible validation uses an unscaled E/H characteristic
matrix with 100-digit arbitrary precision, rather than repeating the native
scaled log-state recurrence. Sweeps exercise matched propagation, opaque
absorbing slabs, lossy and lossless periodic stacks, near-zero-index layers,
large index contrast and asymmetric reciprocity. Reference is the finite
represented input, not a continuum accuracy or physical experimental claim.
The independent Python oracle requires mpmath.

Replay:
```bash
verification/experiments/optical_log_stack/run.sh . /tmp/toxal-log-stack
```

Observed 122-case replay: 22 cases had baseline transmitted power equal to
zero by binary64 underflow and retained a finite log-power output. Maximum
absolute natural-log error was 1.555e-11; maximum wrapped phase error
1.192e-13 rad; maximum complex reflection error 7.184e-17 versus the
100-digit reference. These are finite benchmark observations, not universal
error bounds. The baseline's linear underflow is an expected representation
limit rather than a defect in its existing API.
