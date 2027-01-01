# Analytic joint frequency and material sensitivity of a passive scalar stack

Differentiate all layers simultaneously with respect to eta=log(omega),
holding their physical thicknesses and the real exterior indices fixed.
For each layer the caller can supply a local complex material slope
dn/deta; omitted slopes mean nondispersive layers. This is a declared
differential material model, not a reconstructed dispersion curve or
measured material fit. At a passive-domain boundary the result is the
directional derivative of the analytic extension; only admissible
passive perturbation directions are physically within this model.

Write u=k0*d, delta=n*u, so u'=u and delta'=u(n+n').
The scaled backward derivative-state transfer is [C,-U;n²U,C], with
C=(1+exp(2i delta))/2 and U=(exp(2i delta)-1)/(2i n).
C'=i delta' exp(2i delta), and for ordinary phases
U'=(delta' exp(2i delta)-U n')/n.
For small z=2i delta this expression can cancel; instead use
U=u exprel(z), U'=u[exprel(z)+2i delta' exprel'(z)] and
convergent independent series for exprel and its derivative.
The lower matrix entry has derivative 2 n n' U+n²U'.

Every layer contributes to the same tangent propagation. Positive
nominal normalization gauges are treated as frozen constants and
shared by nominal state and tangent. This preserves ratios independently
of normalization discontinuities; the explicit accumulated phase
derivative restores the physical factored propagation:
complex log transmission slope = i sum(delta') - den'/den.
Twice its real part yields d log(T)/deta, imaginary part is the local
unwrapped transmission phase derivative, and the quotient rule yields
complex reflection derivative and dR/deta.
Unlike finite differences of linear T this remains meaningful after
normal transmitted power underflows. For nondispersive layers the
result equals the sum of per-layer thickness tangents weighted by u.

One directional material/frequency derivative costs O(number of layers),
not O(number of layers squared). No global dispersion fit, general
relative error guarantee at zero slope, physical device validation,
or continuum certification. The finite passive scalar phase-resolution
policy and platform-dependent wide arithmetic apply.

Independent replay uses 100-digit unscaled characteristic matrices
differentiated directly with n(eta)=n0+eta n' and u(eta)=u0 exp(eta),
plus independent high-precision numerical derivatives of the primal.
It also records fixed-step binary64 central differences only when
the perturbation is passive and local relative to the stated index.
Requires mpmath.

```bash
verification/experiments/optical_log_frequency_sensitivity/run.sh . /tmp/toxal-frequency-sensitivity
```

Observed 144 joint material/frequency cases, with 12 additional
high-precision numerical derivative controls. Twenty-four nominal
linear transmitted powers underflowed yet retained finite native
log-power slopes. Maximum absolute errors versus the independent
100-digit unscaled reference: log(T) slope 2.752e-11, local phase
slope 4.337e-10, complex reflection slope 2.195e-13, reflectance
slope 3.850e-15. In 118 admissible fixed-step central-difference
controls (eta step 1e-5), the maximum observed binary64 log-power
slope error was 1.881e-5. Large propagation-phase derivatives are
included. These are benchmark observations, not universal accuracy
bounds or claims against other finite-difference methods.
