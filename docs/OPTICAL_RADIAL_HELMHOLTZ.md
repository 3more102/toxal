# Separable scalar radial open-domain radiation reference

The new native `solve_radial_helmholtz` is a scalar mathematical
two-dimensional polar Fourier-mode reference on a homogeneous annulus.
It is not a general 2D or 3D wave solver or vector Maxwell solver,
does not model arbitrary geometry/material, radiation patterns, devices
or hardware. Dimensionless radius x=kr over [.25,10000], nonnegative
integer angular harmonic m<=32; inner radius positive, unit Dirichlet
value. Real homogeneous medium, exp(-i omega t), radial ODE
`(x u')' + (x - m²/x)u=0`.

The outgoing continuum solution is H_m^(1)(x) normalized at inner
radius. Exact outgoing Dirichlet-to-Neumann derivative at finite outer
radius x=R is g=H'/H. Compute real part using normalized J,Y, and
imaginary part using Wronskian 2/(pi R |H|²), maintaining positive
outgoing flux even when Y dominates. Approximate ABCs:
* Sommerfeld g=i
* curvature-corrected g=-1/(2R)+i
* angular asymptotic g=-1/(2R)+i[1-(4m²-1)/(8R²)], through inverse
  radius-squared order, allowed only R>=max(4,2m), not valid near arbitrary
  turning points. These are Robin conditions, not a PML.

At any real outer radius the homogeneous incoming/outgoing Hankel
amplitude ratio is rho=-(H/conj H) (D-g)/(conj D-g), D=H'/H.
This is the analytic continuum boundary reflection, not a measured
FEM field or total physical power. Exact DtN has rho=0 by derivation.
The finite-continuum field with that ABC is normalized
[H(x)+rho conj H(x)]/[H(a)+rho conj H(a)].
This separates **boundary-truncation error** from numerical mesh
dispersion and interpolation error. Native solver uses conforming P1
radial FEM with 4 point Gaussian integration, complex tridiagonal
partial adjacent row pivoting, O(N) storage and arithmetic.
The solver reports measured pivot swaps, true assembled free-row
residual relative to summed row term magnitudes, and normalized
dimensionless boundary fluxes x Im(conj u u') with input from weak
reaction. Flux conservation/residual are not field-error guarantees;
a deliberately coarse algebra stress shows exact boundary and tiny
residual but large continuum mesh error. Tiny flux for large m near
evanescence is a normalized mathematical quantity only.

Dedicated native CTest and reproducible independent SciPy study:
4 ordinary angular modes, 3 outer radii, 3 mesh sizes, all 4 boundary
types, 12 nonuniform-grid controls, 4 near-evanescent high-mode
controls, 6 deliberately coarse algebra/pivot controls. Independent
12-point quadrature and complex banded solver plus analytic Hankel
references, common observation interval [2,6] for truncation sensitivity.
A separate sampled large-N benchmark reports CPU time and process RSS
(illustrative host observations only). No physical measurements or
general error guarantee are claimed.
