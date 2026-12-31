# Three-dimensional split-field optical PML reference

The separate native solve_optical_fdtd_pml_3d extends the homogeneous
lossless isotropic nonmagnetic 3D Yee model with matched absorbing
collars. It is a Berenger split-field PML, not a uniform electric-only
conductivity sponge or a one-dimensional impedance termination. It does
not change the separate 1D or periodic 3D solver. This implementation
uses periodic backing beyond the two absorbing collars of each enabled
axis: the residual wave can wrap through that backing if layers are
too thin/weak. It is not an infinite-domain guarantee, PEC-backed PML,
CPML, arbitrary material interface, scattering/antenna device or
dispersive constitutive solver.

For component a and transverse cyclic axes b,c, split E_a=E_ab+E_ac,
G_a=G_ab+G_ac (G=Z0 H). Let sigma_b(x_b)>=0 denote the physical temporal
relaxation rate in direction b, matched for electric and magnetic fields
in the homogeneous dielectric. In the continuum:

    dG_ab/dt + sigma_b G_ab = -c dE_c/db
    dG_ac/dt + sigma_c G_ac = +c dE_b/dc
    dE_ab/dt + sigma_b E_ab = +c/epsilon_r dG_c/db
    dE_ac/dt + sigma_c E_ac = -c/epsilon_r dG_b/dc.

The split equations correspond to directional complex stretch
1+i sigma_b/omega for exp(-i omega t) under this sign convention.
Because electric and magnetic relaxation match, the continuous
interface has matched impedance for the homogeneous medium. In a graded
finite grid, numerical interface reflection, evanescent/near-grazing
behavior and finite collar effects remain possible.

Advance the four equations per component with centered damping and
Yee staggered differences. The scalar update factor is
A=(1-sigma dt/2)/(1+sigma dt/2) and derivative multiplier
B=c*dt/dx_b/(1+sigma dt/2), divided by epsilon_r on E equations.
Sigma_b is evaluated at the b-coordinate of the actual Yee component,
integer for transverse E and half-grid for transverse G, including at
corners where two directional split damping rates are simultaneously
nonzero. Each enabled axis uses two non-overlapping collars with rate
sigma_max * (depth/thickness)^grading_order. The doubled backing region
is periodic. Disabled axes require zero thickness and rate. Order1..8,
strict full multidimensional CFL, and sigma_max*dt<=2 enforce finite
nonnegative local damping-update factors. This local bound is **not**
a general unconditional stability theorem for split-field PML systems;
long-time monitored stability and error are numerical evidence limited
to the fixtures. The undamped limit agrees with the separate native
3D Yee solver within roundoff; the original solver remains unchanged.

The native state keeps twelve split arrays. To initialize a disturbance
in the undamped interior, split_optical_pml_3d provides an equal split,
or users may supply physically consistent directional splits; the
benchmarks use the exact homogeneous Fourier eigenmode split. Never
re-split the combined fields when restarting: retain all twelve arrays.
combine_optical_pml_3d recovers six total staggered components.

Initial/final diagnostics report the positive proxy
V/2 sum(epsilon_r E_total²+G_total_half²), at different staggered times,
not an exact modified energy or exact absorbed power. The maximum
absolute split value includes all updated steps. In PML the usual vacuum
Gauss and lossless-energy invariants are not claimed. In tests, bounded
split magnitudes and interior/total-energy reduction are monitored
explicitly. Independent split-state finite-difference updates and
undamped analytic Fourier wave evolution assess numerical integrity.
The physical PML damped equations are mathematically matched for normal
and oblique plane waves in the continuous homogeneous setting, but
finite-grid reflection/attenuation results are empirical numerical
benchmarks, not hardware, measurement or physical certification claims.
