# Bounded steady 1D passive scalar FVM

An independent native building block for general scalar-transport simulation.
It solves the source-free, constant-velocity, constant-diffusivity equation
d(a c - D dc/dx)/dx = 0 with two Dirichlet concentrations in [0,1], uniform
cells, half-cell distances at the boundaries. Velocity is prescribed; this
is **not** a Navier–Stokes, pressure, turbulence, or multiphase solver.

## Numerical methods

Orient faces along the sign of velocity a. Each conservative shared face
has F=L c_left - R c_right, with L>=R>=0 and L-R=|a|.
Upwind uses L=D/d+|a| and R=D/d. The exponential-fitted
(Scharfetter–Gummel) scheme uses r=R/L=exp(-Pe) and
1/L=-expm1(-Pe)/|a| with Pe=|a|d/D. Zero velocity uses the exact diffusion
limit. Reconstructing the face law with expm1 avoids dividing small differences
of exponentials. A bounded direct prefix/suffix elimination composes those
face equations, giving each cell as a convex interpolation of the prescribed
boundaries. It needs O(n) work and memory, no iterative solver or dense matrix.
Conservation is checked independently from the published rounded cell fields
and one flux per face, not by tautologically filling every face with the same
computed flux. Result fluxes are reported in normalized scalar m/s, with signed
net outward flux and maximum local flux defect. No claim is made about
underflowed values below binary64 representability or continuum error from
uncertain input coefficients.

For constant coefficients and no source, exponential fitting reproduces the
continuous analytical profile at cell centers to working arithmetic accuracy.
The upwind solution is bounded but numerically diffusive. For a=8, D=1,
length=1, c(0)=0, c(1)=1, a conventional centered nodal stencil with h=.5
has negative midpoint -0.5. One fitted cell yields c(.5)=1/(1+exp(4))
approximately 0.0179862; one upwind cell gives 1/6.

Admission: finite positive domain/diffusivity, finite velocity, valid scheme,
two normalized concentrations, 1..1,000,000 cells; unsupported working-range
arithmetic is withheld, not silently replaced. Cell-centered values are not
cell-volume averages. Variable coefficients, sources, general boundary
conditions, time evolution, flow solvers and higher dimensions are future work.

## Reproduction

CMake aggregate tests include five native tests. When Python is available,
CTest also executes the independent standard-library Decimal oracle, comparing
the fitted profile with the continuous analytical formula and upwind with
independently assembled tridiagonal elimination. It writes reproducible
inputs, native outputs, errors CSV and summary JSON in the build directory.

Synthetic, software-only validation; this is not experimental fluid data,
laboratory validation, or a full industrial CFD release.
