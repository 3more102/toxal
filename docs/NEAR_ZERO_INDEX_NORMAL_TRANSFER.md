# Stable normal-incidence near-zero-index transfer

The normal-incidence scattering recursion previously computes
`r_i=(n_left-n_right)/(n_left+n_right)` and factors `1+r_i`.
For small nonzero layer index, rounding can erase a finite interface
transmission or round the denominator of a two-interface composition to zero.
That is avoidable cancellation, not a physical singularity.

For a positive-width layer with |n| < 1e-4, the new normal-incidence solver
uses a scaled backward state (E,D), where D=dE/d(k0 x). For dimensionless width
w=k0 d and delta=n w, the backward transfer has entries cos(delta),
-sin(delta)/n, n sin(delta), cos(delta). Factor out exp(-i delta) from the
matrix; the scaled entries are bounded for passive media. The removable
singularity in exp(i delta) sin(delta)/n is evaluated using
w * [exp(2 i delta)-1]/(2 i delta), with a small-argument series. Normalize
the state each layer and accumulate magnitude in log space plus phase.
This prevents overflow from growing backward factors in the tested absorbing
stack, while preserving attenuation in the transmission.
The ordinary-index scattering recurrence is unchanged, and zero-width layers
continue to be ignored. Exact zero index is still rejected by the input
contract. Oblique-incidence, material and FEM paths are unchanged.

The synthetic sensitivity suite covers positive real index 1 to 1e-20,
imaginary-to-real ratio 0 or .5, width .03/.25/1/3 wavelengths, three
one-sided stack profiles and two exterior index pairs. Extremely small
indices are numerical stress inputs, not a claimed realizable material.
Use independent high-precision analytic transfer states and the existing
native 1D FEM model to distinguish numerical correctness from device
performance. This change does not establish physical ENZ behavior,
high-power operation, material stability, fabrication or measurement.
