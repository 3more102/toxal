# Positive coherent two-sided absorption Gram in passive scalar stacks

For simultaneous, phase-coherent left and right illumination at normal
incidence, normalize incident complex amplitudes to power: tangential
electric amplitudes are a_L/sqrt(n_i), a_R/sqrt(n_e). Each layer's
absorbed power relative to this reference is an Hermitian two-channel
quadratic form A_L|a_L|² + A_R|a_R|² +
2 Re(conj(a_L) C a_R). The cross term cannot be inferred from two
separate single-sided absorptances alone.

Compute the two midpoint fields independently by scaled backward
transfer from opposite directions, reversing the sign of the right
solution's derivative in the common physical coordinate. The midpoint
cosine and sine basis is orthogonal under the layer integral by parity.
The positive moments and logarithmic scale cancellation are those of
the preceding layer-resolved absorption solver. Retain complex physical
midpoint phases in each excitation, and form two complex feature rows
per layer: even and odd field amplitudes weighted by the square root
of the corresponding positive energy moment. Their Gram matrix is the
coherent absorption matrix. Weak positive absorption remains detectable
even when ordinary subtraction I-S* S loses it to rounding.

An incremental complex two-column QR factorization accumulates these
feature rows. The Hermitian matrix is R* R, and its two eigenvalues
are minimum/maximum absorption for unit-total incident power. The
minimum eigenvalue uses det(R* R)=(R00 R11)^2 divided by the maximum
eigenvalue instead of subtracting nearly equal Gram products. This is
a numerical stable-channel estimate, not rigorous rank or perfect
coherent absorption certification. Linear very tiny values may
underflow. Work and storage are linear in layer count.

Compute the independent reciprocal power-normalized two-port scattering
matrix using the two established directional log-transmission solutions.
Check transmission reciprocity and the maximum entry discrepancy
against I-S* S, rather than defining absorption by that subtraction.
A numerical ledger discrepancy above 1e-8 throws. Real positive
exterior indices, passive nonzero scalar layers and the normal log
solver's phase-resolution/range policy apply. No physical-device,
continuum, interval or material-validation claim.

Independent 100-digit reference uses unscaled bidirectional transfer
matrices and direct complex coherent field integrals. Representative
coherent profiles additionally use direct high-precision quadrature.
Requires mpmath.

```bash
verification/experiments/optical_coherent_absorption/run.sh . /tmp/toxal-coherent-absorption
```

Observed 100-stack replay with 972 independent layer matrices and
10 extra direct coherent-field quadratures. Twenty-two positive
weak left-incident losses were not positive by binary64 subtraction
1-R-T. Maximum observed absolute Gram/channel-eigenvalue error
4.604e-17, scale-relative entry error 3.821e-14 (reference scale
above 1e-300), channel-eigenvalue error 4.463e-17, independent
scattering-ledger residual 8.656e-16. Transmitted complex amplitude
reciprocity residual was zero in these cases. These are finite
benchmark observations, not universal error bounds or proof of
physical coherent perfect absorption.

Illustrative declared asymmetric slab (benchmark case 37): its computed
equal-incident-power absorption varies from 0.5610464 to 0.8468783 as
relative phase varies. The total-power-normalized optimum eigenchannels
span 0.5593627 to 0.8485619. This is a modeled coherent interference
effect, not an experimental or device claim.
