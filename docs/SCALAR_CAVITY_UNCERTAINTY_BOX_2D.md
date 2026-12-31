# Continuous scalar-cavity uncertainty box screen (v1)

The finite-scenario layout optimizer optimizes only the listed realizations.
This separate native post-optimization screen examines the Cartesian product
of three closed intervals: low and high relative permittivity and realized
high-material area. It uses the same affine density-bias mapping as the
optimizer, without modifying the returned layout.

For each nominal group density d and nominal area f0, the realized density
is d f/f0 when f<f0, and d+(1-d)(f-f0)/(1-f0) when f>f0; for f=f0 it is d.
Hence realized density is nondecreasing in f (including the endpoint cases).
If max(low permittivity) < min(high permittivity), each cell's interpolated
permittivity is nondecreasing in all three box variables. The positive
consistent-mass matrices satisfy M_min <= M(p) <= M_max in Loewner order,
and the stiffness matrix K is fixed. By the generalized min-max theorem,
every *exact ordered discrete eigenvalue* of K u = lambda M u has its
minimum at the maximum-parameter corner, and its maximum at the
minimum-parameter corner. This ordered-index statement remains true
through interior degeneracies; it does not identify a traversing mode
branch or certify mode separation inside the box.

The code performs exactly two native endpoint Ritz solves and records
actual residual, nearest computed mode gap and operation counts at each.
Both must be converged, separated and below the explicitly requested
relative residual guard. The numerical pad (lambda*(1±guard) rounded
outward one ULP) is a policy margin, not a proven eigenvalue error bound.
It does not establish correct global spectral ordering, continuous-domain
PDE error, physical uncertainty, manufacturing or a full-vector model.

- ScreenedInsideWindow: both padded endpoints fit the requested window.
- EndpointOutsideWindow: a corner is outside the window beyond the pad.
- GuardBand: neither of the above; review or adjust numerical controls.
- UnresolvedEndpoint: at least one endpoint failed the numerical screen,
  endpoints are inverted, or padding is not representable. No aggregate
  interval is returned. Malformed input is rejected instead of guessed.

Independent verification uses v1 CSV records C (configuration), E (two
endpoint witnesses), S (nine finite interior native scenario witnesses),
strict complete/unique record inventory and independently assembled
consistent P1 matrices. See verification/scalar_cavity_uncertainty_box_2d.
The reference grid is a corroborating numerical experiment, not the proof
of monotonicity. Finite training improvement is not promised to improve
this wider numerical screen. Only generic closed scalar passive fixtures.
