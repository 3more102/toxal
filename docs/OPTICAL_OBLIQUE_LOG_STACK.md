# Oblique passive multilayer log response

This opt-in scalar solver extends the normal log-domain stack concept to
TE and TM polarization, total internal reflection and cutoff. Input is
normalized conserved tangential wavevector s=k_parallel/k0, equivalently
n_i sin(theta), rather than an angle. The direct represented s makes
critical equality s=n_exit deterministic and allows adjacent floating-point
neighbors to be distinguished. Incident s must satisfy 0<=s<n_i.

The longitudinal passive branch is q=sqrt((n-s)(n+s)), with positive
real/imaginary components as permitted by the passive index. For TE the
tangential wave admittance is Y=q; for TM Y=n²/q. The backward E/H state
matrix has off-diagonal terms -i sin(q*u)/Y and -i Y sin(q*u).
Factoring exp(i*q*u) bounds the growing factors, and the exprel series
evaluates sin(q*u)/q's finite limit at critical internal q=0. For TM
the nonzero epsilon is kept explicitly. Normalize states and accumulate
logarithm and phase independently; no underflowed amplitude is inverted.

At the exit TE uses finite seed (1,q_e), TM (q_e,n_e²). This removes
singular admittance at critical TM. With positive outgoing normal flux,
log(T) is finite and can be meaningful even when linear T underflows.
For exactly critical or evanescent exits, normal flux is exactly zero:
T=0 and log(T)=-infinity, with explicit exit kind to distinguish the
physical finite-model zero from numerical underflow. Tangential amplitude
can remain nonzero for evanescent and critical TE exit. Exactly critical
TM has zero tangential E: log|t_E|=-infinity and phase_defined=false;
its phase field is a zero sentinel, not a measured phase.

Input passive nonzero scalar layers, real positive exterior indices,
normalization, finite output and passive power sanity checks delimit the
method. Real longitudinal phase >1e8 rad is explicitly outside the
supported phase-resolution policy. This is not a rigorous floating-point
or continuum error certificate, anisotropic/vector material simulation,
or physical measurement. Wide arithmetic is platform dependent.

The replay includes critical and adjacent cutoff coordinates, damped
and evanescent layers with severe attenuation, periodic stacks, near-zero
index and grazing-incidence limits, plus the earlier normal log and
optical reference tests. An independent 100-digit unscaled complex
characteristic matrix validates exact represented s and explicitly takes
the q=0 limit. Legacy angle-based output is only a diagnostic when
rounding an angle can change critical-side classification. The independent
Python oracle requires mpmath.

```bash
verification/experiments/optical_oblique_log_stack/run.sh . /tmp/toxal-oblique-log
```

Observed 158-case benchmark: 142 propagating exits, four exact critical
exits, 12 evanescent exits, and 38 propagating cases with expected
legacy linear-power underflow but finite native log(T). Maximum absolute
log(T) error was 5.789e-11, log tangential amplitude error 1.954e-11,
wrapped phase error 5.428e-15 rad, and complex reflection error
4.732e-16 versus the 100-digit unscaled reference. These are observed
finite test errors, not universal bounds.
