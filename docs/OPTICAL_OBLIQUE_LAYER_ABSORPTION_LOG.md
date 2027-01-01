# Oblique TE/TM layer-resolved absorption in the log domain

For the declared passive scalar isotropic nonmagnetic optical model,
compute positive absorbed normal-power fractions in each layer without
subtracting near-equal interface fluxes. The oblique input is direct
normalized tangential wavevector s=k_parallel/k0, not a rounded angle.
The incident normal-wave admittance Y_i normalizes the total power.

Let q=sqrt(n²-s²), epsilon=n², and u=k0*d. At the layer midpoint use
tangential fields E_c,H_c. Away from the midpoint the two field components
are analytic combinations of cos(q z) and sin(q z), with admittance
Y=q (TE) or epsilon/q (TM). The cross terms vanish when integrated on
the symmetric interval (even cosine times odd sine). TE dissipation
uses |E|². TM dissipation also includes the longitudinal component
E_z=-s*H/epsilon, so its energy-density contribution is
s²|H|²/|epsilon|². Omitting this term would be physically incorrect
within the modeled TM field equations.

For x=Im(q)u, y=Re(q)u define scaled moments
Jplus=exp(-x)(sinhc(x)+sinc(y)), Jminus likewise with minus.
Compute Jminus/|q|² via the small-argument expansion using
(x²+y²)/|q|²=u² exactly; this retains the removable finite cutoff limit.
The analytic TE weighted moment is |E_c|² Jplus +
|H_c|² Jminus/|q|². TM uses
|E_c|² [Jplus + s² Jminus/|q|²] +
|H_c|² [|q|² Jminus + s² Jplus]/|epsilon|².
Multiply by u*a*b/Y_i, with n=a+i*b, and the physical midpoint
amplitude squared (including inverse moment scaling).
Combine nonnegative terms in log space. As in the normal layer
solver, absorb the growing moment exponent by cancelling it against
the relative midpoint scale algebraically.

The exit seed is (1,q_e) for TE or (q_e,epsilon_e) for TM, including
exactly critical TM. This supports exact critical and evanescent exits:
normal transmitted flux is zero, but absorbing internal layers need not
have zero dissipation. Exact zero width or zero imaginary permittivity
is log A=-infinity; a positive absorbed fraction that underflows is
distinguished by finite log A.

The global TE/TM response is reused from oblique_incidence_log_stack;
independent layer integral sums provide a power-ledger consistency
check rather than forced closure. Failures of the finite-model domain,
arithmetic range, or residual 1e-8 gate throw. This is a numerical
scalar-model result, not a rigorous interval proof, continuum
discretization error estimate, material validation, or measurement.

Independent reproducible reference: 100-digit unscaled E/H transfer
matrices and independent component-wise electric field integrals,
including direct arbitrary-precision quadrature of representative
profiles. Requires mpmath.

```bash
verification/experiments/optical_oblique_layer_absorption_log/run.sh . /tmp/toxal-oblique-absorption
```

Observed 164-stack replay: 148 propagating, four exactly critical and
12 evanescent exits; 1,940 layer rows independently checked (1,908
positive losses and 32 exact zero). Thirty-eight positive layer losses
underflowed in linear power with finite log loss; 19 stacks had positive
total absorption not positive using binary64 1-R-T subtraction.
Seven direct arbitrary-precision quadratures checked the positive
integrals. Maximum observed absolute logA error 2.499e-11, linear
fraction error 5.304e-17 and native ledger residual 6.652e-17.
The TM longitudinal field fraction approached one in extreme declared
near-zero-index cases (rounded to 1.0), demonstrating why it cannot
be omitted. These are finite benchmark results, not universal error
bounds or physical-performance claims.
