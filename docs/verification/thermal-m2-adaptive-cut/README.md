# Adaptive heat with an unresolved cut and prescribed material changes

This is a one-tetrahedron, semi-discrete reference. It validates temporal
adaptivity, energy accounting and additive loads. It does not measure
spatial convergence, nonlinear material laws or runtime performance.

The unit reference tetrahedron has insulated boundaries, unit geometry,
and prescribed spatially uniform conductivity and heat capacity both
equal to `1+t`. The simulation runs from `t=0.25` to `0.75`, with initial
nodal temperature rises `(0.2, 0.7, -0.4, 0.3)` K. The combined volumetric
load is `1000 max(x-3/4, 0) + 2t^2`. The ramp is specified by the signed
nodal representation and the polynomial by the timed callback.

## Independent result

The positive region is a tetrahedron of width `1/4`. Its total ramp
power is `1000 (1/4)^4 / 24 = 1000/6144 W`. An inactive-node P1
moment is `1000 (1/4)^5 / 120 = 1000/122880 W`, and subtracting three
such moments from the total gives the active-node load. These formulas
come from integrating over the clipped simplex, not from the solver's
quadrature.

Set `u=(1+t)T`. The unit-material matrices satisfy
`M u' + K u = f(t)`, with `M=(I+11^T)/120` and the stiffness matrix
equal to one sixth of a star graph Laplacian centered at the origin
node. The constant mode has generalized eigenvalue zero; the axial
mode `(-3,1,1,1)` has eigenvalue 80, and the two transverse modes
with origin value zero and vanishing sum have eigenvalue 20.
The nonconstant modes have constant forcing and a closed-form
exponential solution. The mean is obtained by integrating the clipped
power and `2t^2` in closed form. This reference checks all four
temperatures at every accepted published time.

Each macro-step ledger is checked independently against the sum over
its two accepted half steps, using right-endpoint quadrature for BE and
trapezoidal quadrature for CN on the temporal polynomial, and the exact
ramp power. The recorded temporal quadrature error relative to the
physical heat integral is distinct from the discrete first-law closure.
All runs reject at least one trial; only committed macro-steps appear
in the published field history and energy ledger. The negative control
passes first-law closure while incorrectly missing 0.08138020833 J:
it supplies the same clipped ramp via the point-sampled spatial callback
rather than the exact-cut input, and no sample reaches the active region.

## Linux Release result

| Scheme | Absolute tolerance | Accepted / rejected | Max accepted-field error (K) | Physical heat error (J) | Max closure (J) |
|---|---:|---:|---:|---:|---:|
| BE | 1e-3 | 22 / 4 | 5.41582e-3 | 1.57124e-3 | 2.52e-17 |
| BE | 1e-4 | 70 / 4 | 1.73504e-3 | 5.04141e-4 | 4.21e-17 |
| BE | 1e-5 | 221 / 4 | 5.51044e-4 | 1.60166e-4 | 6.42e-17 |
| CN | 1e-3 | 8 / 4 | 8.71067e-4 | 6.72078e-5 | 5.20e-17 |
| CN | 1e-4 | 15 / 3 | 2.01447e-4 | 2.65272e-5 | 3.99e-17 |
| CN | 1e-5 | 31 / 4 | 4.69859e-5 | 7.80886e-6 | 5.55e-17 |

Reproduce using a Release build with `TOXAL_BUILD_TESTS=ON`. The
`toxal_unit_tests` CTest group runs the production-solver regression;
the log prefix `M2_ADAPTIVE_MODES` reports the exact measured rows.
No solver implementation, competing product or platform comparison
was changed or tested here.

On the Linux 6.18.64 Xeon Platinum 8573C host with GCC 14.2, the six
science rows were byte-identical over three focused Release runs on
one logical CPU (SHA-256
`058ac2bcdfd29dd8c7a870ccf703d00e991bc4d00e323ae1928ce65ed436a3e0`).
