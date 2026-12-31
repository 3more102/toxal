# Scalar lossless optical Bloch dispersion in one dimension

solve_optical_bloch_1d(wavelength_m,layers) accepts one declared planar
period of isotropic, lossless, real-positive-index nonmagnetic dielectric
layers at normal incidence. It returns normalized Bloch phase per period and
attenuation per period for the decaying branch. No lateral or polarization
coupling, material dispersion, loss, 2D/3D photonic-crystal or full Maxwell
mode computation is implied.

For dimensionless phase δ=k0*n*d, the forward layer transfer on the
electric field and its derivative with respect to k0*x is

    [ cos δ       sin δ/n ]
    [-n sin δ     cos δ   ]

The product M of one period has unit determinant analytically. Its
discriminant D=tr(M)/2 gives Bloch eigenvalues through λ+1/λ=2D.
For |D|<1 the branch phase is acos(D), attenuation zero; for |D|>1 it
is 0 or π according to trace sign and attenuation acosh(|D|).
This attenuation is spatial evanescence of the lossless periodic model,
NOT absorbed optical power. A finite device's transmission also depends
on interfaces and number of cells.

The solver scales each layer and matrix product before multiplication.
The sign and log magnitude of D remain available beyond the representable
double range, with half_trace absent for overflow. Stable
logD + log1p(sqrt(-expm1(-2 logD))) computes acosh without exponentiating
large logD. Storage is constant in layer count aside from the caller's
input span; computational work scales linearly in count.
A propagated roundoff estimate is a diagnostic, not an interval-certified
bound. If it cannot distinguish the declared edge neighborhood from a
propagating or stop band, the result is unresolved, without phase or
attenuation. The default edge neighborhood | |D|-1 | <= 1e-12 is not an
exact band-edge or a physical bandwidth claim.

Example: two quarter-wave layers, nH=2.05 and nL=1.45, design wavelength
650 nm, have D=-(nH/nL+nL/nH)/2 and attenuation ln(nH/nL).
At extreme mathematical stress contrasts or cancellation, do not interpret
an approximate returned trace as a resolved mode unless its class is
resolved. No physical measurement or realized photonic device was tested.
