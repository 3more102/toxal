# Fixed circular-eigenmode dielectric stack and log polarization

This opt-in normal-incidence scalar-channel model represents each
layer by two declared passive positive-real complex dielectric
eigenpermittivities, epsilon_plus and epsilon_minus, in a **common
fixed transverse circular basis** e+=(x+i y)/sqrt(2),
e-=(x-i y)/sqrt(2). A unitary diagonalization of this declared
two-channel dielectric response permits scalar channel propagation.
It is not a reconstruction of a specific magnetic/gyrotropic material,
nor a general rotated anisotropic or polarization-converting model.

A supplied nonzero finite laboratory Jones vector (Ex,Ey) is normalized
to unit incident normal power. Circular amplitudes are
a+=(Ex-i Ey)/sqrt(2), a-=(Ex+i Ey)/sqrt(2), with fixed laboratory
axes for both reflection and transmission (not a helicity convention
that flips labels when the wave reverses). Each circular mode is
solved using the existing passive scalar logfile and positive
per-layer absorption integration. Their outgoing coherent amplitudes
have independent logarithmic magnitude and phase. Normalize them in
the log domain before exponentiation, so even if both transmitted
linear powers underflow, their relative polarization remains
numerically defined.

Return linear/log reflected and transmitted powers with normalized
Stokes parameters S1=(|Ex|²-|Ey|²)/I,
S2=2 Re(Ex conj(Ey))/I, S3=-2 Im(Ex conj(Ey))/I in that fixed
laboratory basis. A computed exact zero output field has
polarization_defined=false and zero sentinel Stokes coordinates,
rather than dividing by zero. Linear tiny reflected powers can
underflow if the underlying scalar reflection itself vanishes in
binary64. The absorption is the positive incident modal-weighted
sum of independent layer integrals, not subtraction 1-R-T.
An independent energy ledger must close within 1e-8.

Passive normal incidence, real positive exterior indices,
positive-real eigenpermittivities with nonnegative loss, nonmagnetic
model, and preceding scalar resonance/range/phase-resolution limits
apply. No arbitrary mode coupling, tilted axes, general tensor Maxwell
solution, continuum error certificate or material/experimental claim.

Independent 100-digit unscaled characteristic matrices solve each
channel. The reference reconstructs the full laboratory Jones vector
and then computes Stokes directly, rather than native circular
cross-term formulas; positive per-layer absorption integrals
are independently evaluated. Requires mpmath.

```bash
verification/experiments/optical_circular_polarization_log/run.sh . /tmp/toxal-circular-polarization
```

Observed 75-case replay against independent 100-digit complete Jones
reconstruction. Six outgoing powers underflowed while their
normalized Stokes vectors remained defined; five computed zero
fields were explicitly marked undefined. Lowest finite transmitted
log-power was -22208.0435706 in a declared opaque pure-circular
channel; normalized S3 remained -1. Maximum observed absolute
log-power error 1.841e-12, normalized Stokes component error
1.058e-15, native energy-ledger residual 8.072e-17. These are
finite-model numerical observations, not universal error bounds
or material/device claims.
