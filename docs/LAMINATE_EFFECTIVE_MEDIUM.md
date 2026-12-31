# Passive dielectric laminate effective-medium model

The native optical laminate API estimates a local homogeneous uniaxial
relative permittivity from planar isotropic, nonmagnetic dielectric
constituents. Supply nonnegative thickness fractions summing to one
(with a 1e-12 input-rounding tolerance) and finite complex permittivity
with positive real and nonnegative imaginary part for every constituent.
It evaluates

    epsilon_parallel = sum(f_i epsilon_i)
    epsilon_normal = 1 / sum(f_i / epsilon_i)

using extended arithmetic and scaled reciprocal summation. These are
the quasistatic lamellar arithmetic and harmonic limits. The symmetric
complex tensor for finite nonzero layer normal n has

    epsilon = epsilon_parallel I +
              (epsilon_normal - epsilon_parallel) n n^T

where n is normalized. Tensor order xx, yy, zz, xy, xz, yz.

The new homogeneous slab solver uses the optic axis normal to the
interfaces. For tangential index s = n_inc sin(theta), normalized
longitudinal squared wavenumbers are

    q_TE² = epsilon_parallel - s²
    q_TM² = epsilon_parallel (1 - s² / epsilon_normal)

with outgoing/decaying root, TE admittance q, TM epsilon_parallel/q,
and real positive isotropic exterior media. A scaled backward
tangential E/H state avoids growing passive propagation factors;
the removable sin(qkd)/q limit handles critical longitudinal phase.
The outputs use tangential electric reflection/transmission and
normal-power R/T/A. Exactly critical and evanescent exits have
zero normal transmitted power. At exactly critical TM exit the
tangential E transmission is zero.

## Validity
This is an ideal local subwavelength quasistatic effective-medium
model. It does not imply a finite multilayer is exactly represented
by the averaged tensor. Verify the specific period/wavelength,
contrast, incidence and termination using explicit finite-layer
simulation; resonances and interface phase can invalidate the
homogeneous approximation at moderate periods. Even small geometric
period is not a universal error bound. The native explicit isotropic
stack and ideal anisotropic slab remain distinct numerical models.

No negative-real or active constituent, full-vector tilted-axis
scattering, spatial dispersion, magnetic response, nonlinear
response, wavelength-dependent material law, fabrication or measured
metamaterial performance claim is made. Tensor orientation is an
algebraic operation; the slab solver only uses its normal-axis
principal values. Complex inputs are evaluated at the supplied
wavelength; arbitrary extreme floating-point regimes may be rejected.
