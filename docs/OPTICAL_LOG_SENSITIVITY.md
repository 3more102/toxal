# Analytic optical log-thickness sensitivity

For the normal passive scalar log-domain stack, differentiate with respect
to the dimensionless thickness coordinate u=k0*d of one selected layer.
Fixed parameters are wavelength, the complex layer indices, and all
other widths. For a zero-width selected layer the analytic derivative
is the right derivative of the admissible nonnegative-width model.
Multiply by k0=2*pi/lambda to convert to a derivative per metre.

In the scaled backward E/derivative state, C=(1+exp(2 i n u))/2,
U=(exp(2 i n u)-1)/(2 i n), and the matrix is [C,-U; n² U,C].
Its selected-coordinate derivative is analytic:
C'=i*n*exp(2 i n u), U'=exp(2 i n u). This avoids cancellation
from finite differences even at u=0 and near-zero index. Each
unselected transfer propagates the existing tangent; the selected matrix
also injects its derivative acting on the nominal outgoing state.

Positive normalization scales at the nominal evaluation are treated as
fixed gauges. Primal and tangent share each scale; this preserves
derivative-to-primal ratios and does not differentiate the nonsmooth
max-normalization rule. At the entrance the complex logarithmic
transmission derivative is i*n_selected - den'/den, restoring the
derivative of the factored propagation phase. Twice its real component
is d log(T)/du; its imaginary component is the local **unwrapped**
transmission phase derivative, not a derivative across a principal
phase branch discontinuity. The quotient rule yields the complex
reflection derivative and dR/du=2 Re(conj(r)*r').

The API returns these four sensitivities without requiring representable
t or T. It is a separate opt-in calculation, not a change to existing
normal or oblique solvers. Cost is linear in layer count for one selected
coordinate; computing all coordinates by repeated calls is quadratic.
No adjoint performance or universal relative accuracy near vanishing
derivatives is claimed. The finite passive scalar model, real phase
resolution policy and wide-platform dependence are inherited from the
log-stack approach. No physical measurement or continuum certification.

The independent benchmark uses 100-digit *unscaled* complex transfer
matrices and analytic derivatives, with additional mpmath.diff checks
on the unscaled primal only. Compare the native tangent to central or
right finite differences of the existing binary64 log-power response,
and record whether conventional transmitted-power finite differences
can even be formed. Replay requires mpmath for the independent oracle.

```bash
verification/experiments/optical_log_sensitivity/run.sh . /tmp/toxal-log-sensitivity
```

Observed 156-case replay, plus 15 independent 100-digit numerical derivative
controls: maximum absolute log-power slope error 2.027e-16, local phase
slope 2.086e-16, complex reflection slope 1.130e-16, and reflectance slope
1.914e-17. Sixteen nominal linear-power underflows made corresponding
legacy finite differences unavailable; the native logarithmic slopes
remained finite. The same benchmark's binary64 log-power finite differences
had maximum observed error 4.515e-6 (fixed dimensionless step 1e-5,
including one-sided derivatives at zero width). This is a controlled
comparison at that step, not a guarantee against all alternative
finite-difference methods or step selections.
