# Uniaxial dielectric TE/TM multilayer log response

This opt-in finite optical model extends the scalar isotropic stack to
nonmagnetic uniaxial dielectric tensors diag(epsilon_t,epsilon_t,epsilon_z),
with optic axis normal to interfaces. Both represented dielectric
components have strictly positive real parts and nonnegative imaginary
parts. Real positive isotropic exterior indices and direct conserved
tangential index s=k_parallel/k0 describe incidence.

TE ordinary mode has q²=epsilon_t-s² and admittance Y=q. TM
extraordinary mode has q²=epsilon_t*(epsilon_z-s²)/epsilon_z and
Y=epsilon_t/q. Even for passive dielectric components, the extraordinary
q² can have negative imaginary part below a longitudinal cutoff.
Select the longitudinal square root with Im(q)>=0 (positive real
root when purely real), not the conjugate of q². Its real part may
then be negative. This is a decaying phase convention, not an assertion
of negative material refractive index.

The backward E/H matrix off-diagonal entries are -i sin(q*u)/Y
and -i Y sin(q*u), u=k0*d. Factoring exp(i*q*u) out of the
matrix yields bounded complex propagation and a removable
sin(q*u)/q via an exprel series exactly at internal cutoff.
For the extraordinary mode keep epsilon_t explicitly, including
the axial ENZ-like small-positive dielectric regime. Normalize
the state and track the removed logarithmic magnitude and principal
phase. The exterior TE or TM seed uses the corresponding finite
critical state; outgoing normal flux and tangential amplitude
semantics match the earlier oblique isotropic log API.

The returned log transmitted normal power remains finite for
propagating exits even if linear T underflows; critical and
evanescent exits have exactly zero normal flux in the represented
model, with log T=-infinity and explicit status. Exactly critical TM
has zero tangential electric field and undefined transmission phase.
Passive power sanity checks, finite arithmetic/range failures, and
the real per-layer longitudinal phase limit 1e8 rad constrain
the implementation.

This does not model hyperbolic or negative-real tensors,
rotated axes, off-diagonal anisotropy, magnetic materials,
general vector mode coupling or physical measurements. It is
not an interval-certified error bound. Wide arithmetic is
platform dependent. Existing isotropic APIs remain unchanged.

Independent 100-digit arbitrary-exponent unscaled E/H characteristic
matrices solve ordinary/extraordinary dispersion directly; the
unscaled equations are invariant under q sign reversal. Replay also
checks isotropic reduction and exact/adjacent exit cutoff. Requires
mpmath.

```bash
verification/experiments/optical_uniaxial_log_stack/run.sh . /tmp/toxal-uniaxial
```

Observed 140-case benchmark: 134 propagating, two exact critical and
four evanescent exits, 16 propagating linear-power underflows with
finite log(T), and 11 extraordinary negative-imaginary-q² layer
occurrences. Twenty isotropic controls agreed in log(T) within
6.662e-16. Maximum observed absolute reference errors: log(T)
5.353e-8 (at reference log(T) about -8.885e8, relative 6.025e-17),
log tangential amplitude 2.677e-8, wrapped phase 2.084e-13 rad,
complex reflection 6.798e-17. Lowest finite log(T) was about
-1.777088858e9 in the declared anisotropic evanescent-layer model.
These are finite-model numerical observations, not universal
accuracy bounds or physical-performance claims.
