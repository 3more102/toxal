# Analytic oblique TE/TM log-thickness sensitivity

Differentiate one selected dimensionless layer width u=k0*d with
wavelength, index, all other layers, exterior indices, polarization and
conserved tangential index s held fixed. The derivative is analytic
and can remain meaningful when the nominal transmitted power underflows,
or when an internal layer is precisely at longitudinal cutoff. A zero
selected width gives the right derivative of the admissible model.

Use the same scaled E/H backward state as the oblique logarithmic
response, with q=sqrt(n²-s²), epsilon=n². The scaled transfer factors
C=(1+exp(2 i q u))/2 and S/q=(1-exp(2 i q u))/(2q) have derivatives
C'=i*q*exp(2 i q u), (S/q)'=-i*exp(2 i q u). Thus neither differentiation
nor nominal transfer needs a singular 1/q at a critical internal layer.
TE uses B=S/q, D=q²(S/q); TM uses B=q²(S/q)/epsilon,
D=epsilon(S/q). The analytic derivative of the selected matrix injects
its tangent acting on the nominal state; remaining matrices propagate
the tangent. Positive nominal normalization gauges are shared with the
tangent, not themselves differentiated.

At the entrance the quotient rule obtains reflection slope r', and
reflectance slope 2 Re(conj(r)*r'). The complex logarithmic state
slope is i*q_selected-den'/den, restoring the factored phase derivative.
Its real part is d log|t_E|/du when the tangential electric field seed is
nonzero, twice that real part is d log(T)/du when outgoing normal flux
is positive, and its imaginary part is the local unwrapped phase slope.
Multiply by k0 for a derivative per metre.

Critical and evanescent exits have exactly zero outgoing normal flux in
this represented model. Their log-power derivative is not a finite
quantity and log_power_defined=false. Exact critical TM additionally
has zero tangential E and undefined log-amplitude/phase derivatives;
tangential_phase_defined=false. Undefined numeric fields carry zero
sentinels, not derivative measurements. Reflection derivatives remain
available. An evanescent exit may have nonzero tangential field despite
zero normal flux. The direct represented s avoids ambiguity from
rounded angle input near criticality.

This is an opt-in finite scalar derivative algorithm, not a rigorous
interval error certificate. Passive model restrictions and per-layer
real longitudinal phase resolution policy are inherited from the
oblique logarithmic response. Wide precision remains platform dependent.
Work is linear per selected coordinate, not an all-coordinates adjoint.

Reference replay uses independent 100-digit unscaled transfer matrices
and their exact analytic derivatives ( q=0 limit included ), with
mpmath.diff of the unscaled primal amplitude for extra controls.
The binary64 fixed-step log-power difference is reported where defined,
not substituted for the native tangent. Requires mpmath.

```bash
verification/experiments/optical_oblique_log_sensitivity/run.sh . /tmp/toxal-oblique-sensitivity
```

Observed 230-case benchmark: 214 propagating, four exactly critical
and 12 evanescent exits. Thirty-two propagating nominal transmitted
powers underflowed while their logarithmic slopes remained finite.
Sixteen nonpropagating log-flux derivatives were explicitly undefined,
including the critical TM tangential-field cases. Fourteen additional
high-precision numerical derivative controls passed. Maximum observed
absolute errors versus the independent 100-digit reference:
log(T) slope 1.071e-15, log|E| slope 5.355e-16, local phase slope
2.190e-16, complex reflection slope 4.462e-16, reflectance slope
1.566e-16. The binary64 fixed-step (1e-5 dimensionless u, right
difference at zero width) logarithmic-power slope comparison had
maximum observed error 4.224e-5. These are finite benchmark results,
not universal error bounds or claims against all alternative finite
difference methods.
