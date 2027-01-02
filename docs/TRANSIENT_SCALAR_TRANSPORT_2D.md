# Two-dimensional periodic passive scalar FVM

A conservative unsplit Cartesian implementation of
dc/dt + d(a_x c-D_x dc/dx)/dx + d(a_y c-D_y dc/dy)/dy = 0
on a rectangular periodic grid with prescribed constant vector velocity,
positive diagonal diffusion, and normalized initial concentrations [0,1].
Cell indexing is i+nx*j. Each right/top face is represented once, including
the periodic seam. This component does not solve momentum, pressure,
turbulence, or multiphase flow.

Both upwind and stable exponential-fitted spatial fluxes are supported.
For each direction, coefficients L,R>=0 satisfy L-R=a, with the
exponential-fitted smaller coefficient evaluated using
abs(a)*exp(-Pe)/(-expm1(-Pe)). The no-advection limit is centered diffusion.
The unsplit five-point convex update admits Forward Euler and SSPRK2
only under the combined two-direction condition
dt*((Lx+Rx)/hx+(Ly+Ry)/hy) <= 1. This avoids a false stability claim based
on per-axis bounds alone. Equal substeps reach the requested duration and
are rejected if step/work caps would be exceeded. nx,ny>=3; total cells
<=1,000,000, steps<=1,000,000 and stage-cell-updates<=100,000,000.

Fluxes are physically evaluated for the current field, and for the Euler
stage where SSPRK2 needs it, multiplied by the perpendicular face length
and integrated in time. Hence the public x/y ledger values and mass are
normalized scalar times m². Global mass drift and per-cell residual use
the represented returned fields/ledger, not forced conservation zeros.
Underflow may round to zero; nonfinite/unsupported output and work ranges
are rejected. Accuracy is measured against declared mathematical
benchmarks, not laboratory data or a complete CFD system.

## Verification

Five native tests cover constant fields and physical face units, diagonal
corner pulse conservation with the combined CFL, transposed axes and ledger,
spatial first-order upwind and second-order fitted refinement against a
continuous two-dimensional manufactured Fourier wave, and invalid domain/
work budget controls.

The standard-library Python oracle independently diagonalizes the
periodic discrete operator in both Fourier axes; it propagates each
mode for the actual step count and computes both integrated oriented
face ledgers. It exercises anisotropic diffusion, rectangular grids,
high signed velocities, both schemes/integrators and random/pulse/wave
initial fields. The CTest harness records native outputs, CSV errors and
JSON summary in the build directory.
