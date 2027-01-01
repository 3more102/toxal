# Conductive optical sheets coupled to dielectric multilayers

This finite scalar normal-incidence model adds passive zero-thickness
surface current sheets to the existing dielectric layer approach.
A sheet has declared dimensionless complex surface admittance
g=Z0*sigma; Re(g)>=0, imaginary part may have either sign. The
tangential E field is continuous and H_left-H_right=gE, so the
backward sheet matrix is [1,0;g,1]. No artificial film thickness
or inferred bulk permittivity is required.

For a single sheet between exterior indices n_i,n_e,
r=(n_i-n_e-g)/(n_i+n_e+g), t=2n_i/(n_i+n_e+g), and absorbed
normal incident power fraction A_sheet=Re(g)|t|²/n_i.
The implementation composes exact sheet jump matrices and scaled
dielectric E/H propagation. It normalizes states, tracks complex
phase and logarithmic scale, and returns global reflected/transmitted
power and finite log(T) even when linear transmission underflows.

Per-element absorption is computed positively, independently of
1-R-T. For a sheet, use the normalized sheet electric field and
its actual incident-relative logarithmic scale. For each dielectric
volume layer, the even and odd midpoint field basis eliminates
cross terms in the integral; evaluate the scaled analytic sinhc/sinc
moments with a cancellation-safe small-phase series, as in the
previous layer absorption solver. Combine opacity factors
algebraically, retaining finite log loss when buried sheet or volume
absorption underflows. Reactive sheets and zero loss layers have
zero absorption. A separate numerical energy ledger sanity check
must close within 1e-8; failures throw.

The scalar nonmagnetic passive normal-incidence restriction,
real positive exterior indices, finite range and phase-resolution
limit are explicit. This is a declared surface admittance model,
not a material fit, actual hardware measurement or interval
certificate. Thin equivalent films are an independently testable
limiting model, not used to implement the exact sheet jump.

Independent 100-digit unscaled E/H characteristic matrices and
surface/volume field integrals validate the numerical result.
Requires mpmath.

```bash
verification/experiments/optical_conductive_sheet_stack/run.sh . /tmp/toxal-sheet-stack
```

Observed 94-stack replay: 986 independently validated element rows
(563 positive absorptions, 423 exact zeros); twelve positive element
losses underflowed in linear power while retaining finite log
absorption. Maximum observed absolute errors versus the independent
100-digit direct transfer/integral reference: logA 1.634e-11,
linear absorption 4.928e-17, complex reflection 5.832e-17, log(T)
8.212e-12, wrapped phase 2.172e-16 rad; native energy ledger
5.552e-17. These are finite benchmark numerical observations, not
universal bounds or physical sheet-performance claims.
