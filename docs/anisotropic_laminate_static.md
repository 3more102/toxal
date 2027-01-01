# Passive anisotropic static laminate (G8T20)

A real, symmetric positive-definite tensor is specified for every flat phase.
The planar normal is one coordinate axis; the tangential basis is the other
two. Positive thickness weights are normalized internally (zero allowed).
The model describes a periodic planar cell in the static infinite-lamella
limit. It can represent passive conduction or electrostatics with consistent
units; it does not model finite boundaries, fringing, cracks, heat sources,
material dispersion, contact resistance, or laboratory measurements.

Write a phase tensor in normal/tangential block form
`K_j = [a_j, b_j^T; b_j, B_j]`. Common tangential gradient `g_t` and
common normal flux `q_n` obey
`g_{n,j} = (q_n - b_j^T g_t)/a_j`.
Define `alpha = sum w_j/a_j`, `beta = sum w_j b_j/a_j`, and
`S = sum w_j (B_j - b_j b_j^T/a_j)`. The effective tensor is
`[1/alpha, beta^T/alpha; beta/alpha, S + beta beta^T/alpha]`.
Thus the normal scalar is harmonic, but a full anisotropic laminate is
not obtained by averaging its independent Cartesian entries.

The interface returns the effective tensor, effective flux, every phase's
local gradient and direct tensor flux, and reconstructed average gradient,
flux and energy. The API uses gradient rather than electric field direction
conventions: flux here is K times gradient; negate as needed for heat flux.
Energy here is gradient dot flux, without the factor one half.

The implementation uses extended precision, scaled positive weights, fused
Schur pivots, and reconstructs the local interface flux from the original
tensor. It rejects non-positive or unresolved SPD pivots, nonfinite input,
nonrepresentable nonzero output and reconstruction failure. The rounded
effective tensor must also remain SPD. Residuals are scale-relative checks,
not interval guarantees; local component cancellation and extreme tensor
conditions can lead to abstention or reduced relative component accuracy.

Run `bash verification/experiments/anisotropic_laminate_static/run.sh . OUT`.
The independent oracle constructs and solves the simultaneous phase-interface
equations using exact rational representations of every input binary64
value; the reference does not repeat the Schur reduction. No measurements,
GPU claims, arbitrary orientation homogenization, or certification.

## Observed verification

The 120 declared test cases cover three axes, weight scalings 1e±200,
isotropic and full anisotropic layers, zero weight, zero gradient, up to
eight constituents, and extreme constituent contrast. The exact rational
oracle independently solves for all local normal gradients and the shared
flux, including three unit inputs for the effective tensor. It verifies
gradient, flux and energy averages exactly in the reference.

An early test expected valid binary64 output for a 1e400 positive
constituent contrast; native rejection was correct because a nonzero local
normal gradient rounded to zero. The test matrix now separates 1e200
resolved contrasts from six 1e400 finite model range abstentions, each
supported by an exact rational nonzero-to-zero conversion witness.
The 24 singular/indefinite tensor controls are independently classified
using rational principal minors and determinants.

In one native replay: 90 resolved cases, 24 invalid SPD rejections, six
range rejections, 276 phase rows, 3,462 exact-reference comparisons, maximum
scaled output discrepancy 1.086e-16. For a two-phase equal weighted contrast
1e200, the effective normal value is 2e-100 and transverse value 5e99;
the arithmetic mean would be invalid as normal effective conductivity.
These are synthetic finite-model numerical results, not physical data.
