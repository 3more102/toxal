# Three-dimensional periodic scalar-material Yee reference

This native six-component Maxwell update extends the verified 1D periodic
and finite-interval implementations without modifying either. The new
`solve_optical_fdtd_3d_periodic` entry point models a uniform,
lossless, isotropic, nonmagnetic, nondispersive, positive dielectric
on a three-dimensional periodic Cartesian grid. It accepts independent
axis spacings. All six component arrays use x-fast indexing i+nx(j+ny*k).
The electric component E_a lives at the forward a-directed edge
(with a half-cell offset along a). The scaled magnetic component
G_a=Z0 H_a lives at the corresponding face center (half offsets along
both transverse axes). E is at integer time and G at preceding half time.
The result state can be used for a bit-exact restart. No 3D source,
material interface, absorbing boundary, PML, anisotropy, loss, dispersive
constitutive model, or device measurements are claimed.

Let s_a=c dt/dx_a. Define forward/backward weighted finite-difference
operators D_a^+ and D_a^- as s_a times the adjacent difference. Use
the periodic forward curl C^+ and backward curl C^- built from these
operators. The one-step native Yee update is

    G_new = G_old - C^+ E_old
    E_new = E_old + C^- G_new / epsilon_r

The strict CFL bound is sqrt(sum_a s_a^2)/sqrt(epsilon_r)<1,
including a small floating-point margin. This is the full three-axis
condition, not a reused 1D bound. Axis sizes must each be at least two;
overflowing extents, invalid field arrays and nonfinite data reject.

The normalized modified energy is

    U=V/2 [epsilon_r ||E||^2 + <G^-, G^- - C^+ E>]

with cell volume V=dx dy dz. Periodic summation by parts makes
C^-=(C^+)^T; this quadratic is conserved by exact arithmetic. The norm
identity ||C^+ E||² = sum_ab ||D_a^+ E_b||² - ||div^- E||²
allows a positive square evaluation even near CFL:

    2U/V = ||G^- - C^+ E/2||²
         + (epsilon_r - sum_a s_a²)||E||²
         + 1/4 sum_ab ||s_a(E_b shifted forward along a + E_b)||²
         + 1/4 ||div^- E||².

Here norm sums are over all components/cells as appropriate. All terms
are nonnegative under strict CFL. Multiplication by vacuum permittivity
gives energy in joules for fields in V/m. Modified discrete energy differs
from instantaneous continuum energy. Backward div of epsilon_r E and
forward div of G are invariant because each curl annihilates the matching
divergence. Diagnostics report the maximum absolute scaled divergences
(c*dt times physical divergence) at input/output, not automatic cleaning.
Arbitrary finite nonzero initial divergence remains nonzero.

The discrete homogeneous plane-wave relation is
sin(omega dt/2)=sqrt(sum_a s_a² sin²(theta_a/2))/sqrt(epsilon_r).
Let kappa_a=s_a sin(theta_a/2). Electric polarization must be orthogonal
to kappa, magnetic amplitude sqrt(epsilon_r) times unit(kappa) cross E.
The phase includes the appropriate spatial half offsets and G half time.
Validation compares all six components to these exact discrete modes,
arbitrary initial fields against an independent dense block update,
and same-mode continuum phase convergence on refined periodic grids.
These demonstrate numerical accuracy for the documented model, not
general-purpose 3D optical simulation or physical certification.

Native memory O(Nx Ny Nz) (six returned field vectors); work
O(Nx Ny Nz steps). Diagnostic work adds two O(N) sweeps.
