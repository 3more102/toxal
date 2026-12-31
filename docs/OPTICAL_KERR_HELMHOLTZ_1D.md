# Experimental self-consistent scalar Kerr Helmholtz FEM

The prescribed-intensity `kerr_phase` reference stays unchanged. This
separate native solver resolves the spatial nonlinear field itself,
not a lumped cavity intensity equation and not a time-domain model.

Normal incidence, exp(-i omega t), normalized tangential electric field
with incident amplitude one. Real positive linear relative permittivity
and nonnegative **effective** Kerr coefficient per affine cell:
`epsilon(E)=epsilon_linear+effective_kerr*|E|^2`. The coefficient already
includes a normalized incident-intensity factor; this API does not infer
a real material nonlinear index or optical power.

The mesh is nondimensionalized with s=k0*x. Continuous P1 Galerkin form
uses the existing outgoing Robin boundary convention at the first and
last nodes. The cubic weak term and real Jacobian are integrated exactly
by a three-point Gauss rule. Real/imaginary interleaving yields a block
tridiagonal Jacobian (scalar half-bandwidth three), solved by bounded
banded partial pivoting, with upper fill no wider than six. Newton uses
backtracking on the scaled residual and continuation from the existing
native linear Helmholtz solution. Accepted states are immutable until an
entire nonlinear stage converges. Failed stages reduce the coefficient
increment and never publish a failed trial as an accepted field.

The residual is maximum nodal complex residual divided by the local
dimensionless lumped cell length (with boundary normalization at least
one); convergence threshold is requested tolerance*(1+max|E|).
Cellwise maximum constitutive shift is checked at endpoints because
the norm of a linear complex interpolant is convex. Default normalized
field <=4 and local nonlinear shift <=50% of linear permittivity;
options cannot exceed 16 and 100% respectively. Input resolution requires
dimensionless cell length >=1e-7 and local bound on k*h. These conservative
gates intentionally exclude extremely under-resolved, high-contrast and
unbounded nonlinear regimes, not a proof of unique solutions.

Use `solve_kerr_helmholtz_1d(wavelength,ni,nt,nodes,cells,options)`.
Check `result.converged()` and accepted_fraction==1 before using results
as the requested nonlinear coefficient. If not converged, returned field,
power balance and residual describe the **last accepted partial coefficient**
only. The solver exposes attempted fractions, accepted Newton iterations,
line-search evaluation counts and failed stage reason. On a rejected
stage, initial/final residual refers to the trial stage, not the last
accepted field. The initial linear field may exceed an explicit user bound;
this status is nonconverged, and the reported field is linear only.
Reflectance and transmittance use the same boundary planes as the native
linear solver; lossless R+T conservation is a numerical audit.

Independent verification uses a five-point quadrature/SciPy sparse real
Jacobian with Wirtinger differentiation, directional finite-difference audit,
and independent continuous shooting of the scalar nonlinear ODE. An
analytic matched-medium nonlinear plane wave supplies a separate reference.
See the scoped native CTest `toxal_optical_kerr_helmholtz_1d_tests` and
`verification/experiments/kerr_helmholtz_1d`.

This bounded normalized mathematical coupon solver does not prove
uniqueness, stability, bistability or hysteresis, does not compute
time dynamics, harmonics, lossy, anisotropic, dispersive or vector media,
and provides no physical material calibration, hardware or certification.
