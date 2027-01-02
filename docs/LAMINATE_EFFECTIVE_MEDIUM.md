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

## High-contrast rotated tensor arithmetic

For a non-unit layer normal v, each diagonal now uses the sum of its
two transverse squared components and the normal squared component
directly. It must not subtract `1 - n_i^2` after normalizing: that
difference can round to zero while its product with a much larger
principal permittivity is significant. On a wide exponent format every
possible binary64 normal/epsilon weighted product fits the intermediate
exponent range. Other formats use separate binary mantissas and
exponents for products and combine positive diagonal terms before
final scaling. This also avoids forming a normal-component ratio that
underflows before multiplication by a finite permittivity. Isotropic
principal values return the exact diagonal and zero off-diagonal.

Independent exact-rational replay on 2027-01-02 (synthetic finite
binary64 inputs, GCC 14.2 Linux x86-64) used 1,080 tensors, 12,960 real
scalar components, including complex near-axis, permutation/sign/scale
controls, ordinary values and full exponent-range stress. The previous
implementation had 854 scalar errors above four ULP and lost 393
nonzero representable components. The candidate wide-exponent path
matched every correctly rounded exact-rational reference in this
sample; the separately exercised exponent-weighted calculation had
at most one ULP. Candidate -O0 and -O2 output was byte-identical.
These are sampled numerical checks, not a universal correct-rounding
proof or measured material-property claims.

Reproduce the independent oracle with a C++20 compiler and Python 3
(standard library only), from the repository root:

```sh
mkdir -p /tmp/toxal-tensor-check
g++ -std=c++20 -O2 -Iinclude src/physics/laminate_effective_medium.cpp tests/verification/laminate_tensor_probe.cpp -o /tmp/toxal-tensor-check/O2
g++ -std=c++20 -O0 -Iinclude src/physics/laminate_effective_medium.cpp tests/verification/laminate_tensor_probe.cpp -o /tmp/toxal-tensor-check/O0
python3 tests/verification/laminate_tensor_oracle.py /tmp/toxal-tensor-check/results /tmp/toxal-tensor-check/O2 /tmp/toxal-tensor-check/O0
```

The verifier emits raw inputs, per-binary outputs, per-component
scientific CSV and error summary. An optional baseline executable can
be included before the final two candidate binaries. A local
200,000-tensor ordinary-input timing run (five repetitions on the
shared host, identical accumulation checksum) measured median
0.0403 s previous versus 0.0554 s candidate (~1.38x rotation cost);
an earlier shared-host run measured 0.0375 s versus 0.0894 s.
The benchmark source is tests/verification/laminate_tensor_benchmark.cpp
(compile it in place of the probe above with -O2). Timing is host-
and contention-dependent. This is an explicit arithmetic
accuracy/cost tradeoff, not an application-level speed claim.
No optical propagation, material measurement or fabrication
qualification is implied by tensor rotation accuracy.
