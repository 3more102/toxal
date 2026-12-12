# Temperature-dependent tensor shape: spatial witness

Run `ctest --test-dir build -R '^toxal_nonlinear_tensor_shape_3d$' -V`
after building the corresponding Release target with tests enabled.

The exact stationary field on the unit cube is `T = 300 + x²` K,
with `u=T-300`. The diagonal tensor entries are `4+.2u, 3+.1u, 2+.05u`;
the xy, xz and yz entries are `.4+.10u, -.3+.04u, .1`. These aren't
a scalar multiplier of a fixed tensor. The diagonal dominates the
off-diagonal sums on the reference range. The manufactured volume source
is `-div(K grad T) = -8 - 1.2 x²`. The Dirichlet x=0 face has zero
exact reaction; the film on x=1 has coefficient 4 and ambient 303.1 K,
which delivers 8.4 W inward. The y/z outward fluxes are opposite on
the paired faces, with nonzero flux pointwise. The exact total source
power is -8.4 W. Enthalpy uses `H=3u+.1u²` and the starting field is
the P1 interpolant of the analytical field.

A nonlinear backward-Euler step of 0.125 s isolates spatial error
against this stationary-in-time reference. It does not establish temporal
convergence or validate a moving material front. Row entries below
are Linux Release measurements, not acceptance limits.

| Subdivisions per axis | Tetrahedra | L2 error | H1 seminorm error |
| ---: | ---: | ---: | ---: |
| 2 | 48 | 0.0461168 | 0.275913 |
| 4 | 384 | 0.0118392 | 0.142196 |
| 8 | 3,072 | 0.00298595 | 0.0718334 |
| 16 | 24,576 | 0.000748770 | 0.0360341 |

On this unit-volume domain these are also RMS temperature error in K
and RMS gradient error in K/m. The last estimated rates are 2.00 and
1.00. The largest independently audited balance residual was
4.94e-13 J for the correct law. Finest Robin and Dirichlet budget errors
were 2.97e-6 and 9.30e-7 J respectively. Freezing only the xy/xz
temperature dependence while keeping the analytical boundary loads
increased L2 to 0.00276599 K (3.69×); the corrupted model still closed
the energy audit to about 1.02e-12 J. Closure alone is therefore not a
reliable tensor verification test.
