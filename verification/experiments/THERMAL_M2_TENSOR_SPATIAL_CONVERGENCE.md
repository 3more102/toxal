# Spatial convergence with a curved, time-varying thermal tensor case

The affine space-time fixture can pass at roundoff on a P1 mesh. This
separate verification case adds spatial curvature so refinement has a
measurable effect. It uses the same unit cube, conductivity tensor and
dynamic capacity as the affine fixture, but the exact temperature is

    T(x,y,z,t) = 2 + x + 2y + 3z + t/4 + x(1-x).

For the conservative equation `∂(CT)/∂t − ∇·(K∇T) = Q`, the change
in source from the affine fixture is `x(1-x)/4 + 8 + A(4x−1)` with
`A=1+t/4` and `Kxx=4+Ax`. This includes the derivative of the changing
capacity. The Robin inward heat flux at x=1 is +0.75, and the exact
Dirichlet reaction at x=0 is −8.25 (unit-area faces). Flux corrections on
the paired y and z boundaries use `Kxy·(1−2x)` and `Kxz·(1−2x)` with
opposed signs. Their total signed contribution is zero, even in the
deliberately wrong case that omits both corrections. The volume source
integrates to `9 + 1/24 + t/8`; exact stored energy is
`(1+t/4)(5+t/4+1/6)`.

Four Crank–Nicolson steps of 0.25 s advance to 1 s. The manufactured
storage is quadratic in time; endpoint averaging integrates its linear
derivative exactly, including the manufactured boundary terms. The
degree-three source rule integrates the quadratic source times the P1
basis. Independent Duffy–Gauss integration compares the final finite
element field against the exact temperature and Cartesian gradient.
Each refinement must approach second order in L2 and first order in H1
seminorm. Each independent storage, Robin and reaction error must
decrease, not merely the net discrete balance. The missing-cross-flux
negative control must increase the temperature L2 error despite satisfying
the same discrete balance and integrated Neumann gates.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOXAL_BUILD_TESTS=ON
cmake --build build --target toxal_tensor_spatial_convergence
ctest --test-dir build -R '^toxal_tensor_spatial_convergence$' --output-on-failure
(ulimit -v 1048576; taskset -c 8 ./build/toxal_tensor_spatial_convergence larger)
```

Select a CPU available within the current affinity mask. The larger run
uses grids 8, 16 and 32; CTest uses 4, 8 and 16. Reported timings cover the
four-step solve only. Linux RSS is the cumulative process high-water
mark, not live memory for each individual grid. This test does not
measure adaptive temporal error, scale endurance or another solver.

## Measured results

Two sequential Linux GCC 14.2 Release runs, Xeon Platinum 8370C,
pinned CPU 8, 1 GiB virtual-memory cap. Numerical results matched
exactly across both repetitions.

| Tetrahedra | Free DOF | Temperature L2 | Gradient L2 |
|---:|---:|---:|---:|
| 3,072 | 648 | 3.1754e-3 | 7.1987e-2 |
| 24,576 | 4,624 | 7.9978e-4 | 3.6060e-2 |
| 196,608 | 34,848 | 2.0039e-4 | 1.8039e-2 |

Observed L2 orders 1.989 and 1.997; H1 seminorm orders 0.997 and
0.999. Finest-grid solve time was 2.190–2.230 s with process peak
RSS 83,792–83,880 KiB. Peak per-step errors on the finest grid:
stored energy 2.17e-4 J, Robin 1.96e-5 J and Dirichlet 3.42e-5 J.
All three contracted by at least 3.8× on each doubling. Omitting
only the curved cross terms from the two paired Neumann directions
increased finest-grid L2 error by 55.6× while the discrete heat budget
still closed within 4.34e-12 J. No production kernel/default changed.
See [raw runs](../../docs/verification/thermal-m2-tensor-spatial-convergence/runs.csv).
Fresh local Release validation: 662 unit tests and 125 CTest groups.
