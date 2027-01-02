# Periodic staggered-grid velocity projection

An independent native component for the discrete Helmholtz–Hodge projection
of two caller-supplied finite face-velocity fields on a uniform 2D Cartesian
periodic grid. Index i+nx*j stores x-velocity on the right face and y-velocity
on the top face; each periodic seam occurs exactly once. It is not a
Navier–Stokes time-stepper, physical pressure solver, turbulence model,
or a velocity predictor. The returned scalar correction potential has
units m²/s, not pressure in Pa.

Let D use backward face differences divided by the corresponding spacing,
and G use forward cell differences on the faces. In the periodic uniform
inner product, D=-G*, where * denotes the adjoint. Solve DG phi=D u, with
the zero Fourier mode of phi set to zero. Then u_projected=u-G phi.
The Fourier symbol uses stable real part -2 sin²(theta/2)/h and imaginary
part sin(theta)/h for G; the negative Laplacian eigenvalue magnitude is
lambda=|Gx|²+|Gy|². Form the spectral divergence directly from face fields,
so the zero mode is not affected by a sequential sum of rounded divergence
cells. Preserve both velocity mean modes. The inverse transform of phi
and projected face fields is independently reconstructed.

This is a separable direct DFT, not an FFT. It uses O(nx*ny*(nx+ny))
arithmetic and O(nx*ny) storage. Hard limits are 2..512 in each direction
and at most 100 million counted complex transform terms, including two
forward and three inverse transforms. The declared input cap may be smaller.
The nonzero Laplacian spectral condition number is computed and compared
with the user limit; nonrepresentable eigenvalues or output quantities
fail closed. Numerical projection is audited rather than asserting a
universal divergence tolerance for every scale or condition number.

Returned audits are recomputed from represented binary64 results: RMS and
maximum divergence (s^-1), face mean drift (m/s), potential mean (m²/s),
gradient correction consistency (m/s), and unit-density-free energy and
orthogonality integrals (0.5*sum velocity² times cell area, no mass density).
Energy should not increase for exact projection and the removed gradient
is orthogonal to the divergence-free field. Roundoff prevents asserting
exact zeros. The API rejects out-of-range output; underflow may round to
zero. It provides no physical pressure or experimental fluid validation.

Five native tests cover constant gauge, pure gradient recovery, manufactured
discrete streamfunction plus gradient/idempotence, axis transpose and
two-cell seams, malformed input, work and conditioning caps. The independent
Fraction oracle assembles the periodic mean-gauged negative Laplacian
and solves it by exact dense rational elimination, comparing both face
fields and potential and separately recomputing the conservation, mean,
gradient, and energy audits. CTest emits reproducible input/output and
CSV/JSON metrics in the build directory.
