# Experimental unsplit convolutional 3D optical PML

The existing split-field optical PML remains unchanged. This independent
native solver uses the same full 3D staggered Yee grid for a homogeneous,
nonmagnetic, positive, lossless nondispersive dielectric, with six physical
field arrays and twelve directional convolution histories.

For each derivative in a coordinate direction, the inverse complex stretch
is implemented recursively:
`psi[n]=b*psi[n-1]+a*D[n]`,
`D_eff[n]=D[n]/kappa+psi[n]`,
where
`b=exp[-(sigma/kappa+alpha)*dt]` and
`a=sigma*(b-1)/(kappa*(sigma+kappa*alpha))`.
D is the raw staggered grid difference; native c*dt/dx factors remain outside.
Temporal sigma and alpha have unit s^-1. E and scaled G use matching
profiles but are sampled at their respective integer/half-cell locations.
The polynomial sigma and kappa profiles grade from their interior values
toward the exterior; alpha decreases toward the outer edge. Expm1 evaluation
avoids cancellation in weak memory coefficients. Zero sigma implies no
convolution memory; a nonzero history in a zero-sigma cell is rejected.
Zero profile gives the exact original periodic update.

Call `initialize_optical_cpml_3d(field)` once for zero initial history,
then `solve_optical_fdtd_cpml_3d(grid,dt,profile,state,steps)`. Restart
with the *complete* returned state, not merely its six fields. Each enabled
axis has two outer collars and periodic backing, not an infinite or PEC-backed
domain. The solver validates the original strict 3D CFL, disjoint collars,
finite positive materials, nonnegative sigma and alpha no greater than
2/dt, and 1<=kappa<=8. These conservative gates are not a proof of
unconditional stability. Positive instantaneous field proxy excludes
memory energy; it is not a CPML Lyapunov energy or a precise absorbed fraction.

The synthetic TE packet monitor computes signed x-directed flux using
integer-time E and space/time-centered G from the native Faraday update
in the undamped interior. The independent incident reference uses the
analytic discrete periodic Yee dispersion relation. Flux of the residual
field is separated into backward and forward monitor components. This is a
finite-time monitor-estimated directional residual flux ratio, **not**
a total reflection coefficient: finite collars, periodic wrap leakage,
pulse dispersion and monitor/time truncation can all affect it. At grazing
incidence this distinction is essential. Native comparison also records
remaining field-only energy and interior energy, not just the backward
monitor ratio. Some shifted profiles or narrow collars perform worse.

Use the scoped native CTest `toxal_optical_fdtd_cpml_3d_tests` and the
reproducible driver/oracle under
`verification/experiments/optical_cpml_3d`.

Scope explicitly excludes arbitrary dielectric interfaces, anisotropic or
dispersive materials, waveguide ports, antennas, open-space physical
validation, physical measurements, device fabrication or certification.

The main parameter sweep mixes Courant ratio and relative permittivity
across carrier resolution, so it is not a strict grid-convergence study.
The separate `driver OUTPUT refine` mode holds epsilon, CFL ratio,
physical thickness, and normalized physical sigma/alpha rates fixed as
normal-incidence spatial resolution changes. Both the signed residual
backward-flux ratio and remaining energy are retained; a smaller backward
monitor ratio does not imply smaller total remaining energy.

The standalone `vtk_driver` exports the bounded 6,000-step all-axis test
state, including six Yee fields and twelve convolution histories. VTK
coordinates are a common index lattice for staggered samples rather than
collocated electric/magnetic vectors. The oracle can additionally inspect
all VTK field/history values against its independent replay:
`python oracle.py OUTPUT REFERENCE_OUTPUT late_state.vtk`.
