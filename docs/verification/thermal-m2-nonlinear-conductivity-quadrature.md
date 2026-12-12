# Nonlinear P1 conductivity: four-point volume integration

The default `Centroid` mode stays unchanged. Select
`NonlinearHeatStep3DOptions::conductivity_quadrature =
NonlinearHeatConductivityQuadrature3D::DegreeTwo` for a four-point positive
tetrahedral rule in the 3D nonlinear Picard solver. The P1 shape gradients
are constant, so the stiffness depends on the volume mean of the tensor;
the rule uses the four permutations of
`(0.585410196625, 0.138196601125, 0.138196601125, 0.138196601125)` with
equal weights. It exactly integrates a conductivity that is quadratic in
the P1 temperature, up to roundoff. It is not exact for general laws such
as tabulated materials crossing a knot. Each sampled full tensor is
validated before averaging; invalid samples on other points are not
certified by this finite set. The additional material calls are opt-in.

## Independent manufactured solution

On the unit cube with `u = T - 300`, take `T = 300 + x + t`,
`Kxx = 2 + 8 u²`, `Kyy = 3 + u²`, `Kzz = 4 + 0.1 u²`,
`Kxy = 0.25 + 0.10 u`, `Kxz = -0.15`, `Kyz = 0.05`, and heat capacity 3.
The volumetric source is `3 - 16(x+t)`. Prescribe the exact temperature
at `x=0`, the analytic film ambient `301 + t + (2 + 8(1+t)²)/5` at `x=1`,
and the exact signed Neumann flux on the other four faces. Both the exact
gradient and backward-Euler temperature difference are constant; shape,
load and mixed-face quadrature are exact for this case. Check `t=0.125 s`.

Linux Release, GCC 14.2, AMD EPYC 9V45. Each table entry gives the max
nodal temperature error against the analytic field, not agreement with
another solver.

| Tetrahedra | Centroid (K) | DegreeTwo (K) |
|---:|---:|---:|
| 48 | 0.00360275 | 8.64e-12 |
| 384 | 0.000842427 | 1.24e-11 |
| 3,072 | 0.000203382 | 8.30e-12 |
| 24,576 | 0.0000499031 | 1.19e-11 |
| 196,608 | 0.0000123535 | 2.94e-11 |

On 3,072 tetrahedra, DegreeTwo matched independent enthalpy change,
Robin input, and Dirichlet reaction within 4.47e-12 J each. The centroid
control has a Dirichlet reaction error of 5.13e-4 J despite closing the
discrete energy budget. The test also rejects a negative sampled tensor
that a positive cell-mean test alone could miss. These results apply to
the manufactured law and are not a general numerical accuracy bound.

```sh
cmake --build build --config Release --target toxal_quadratic_conductivity_3d
ctest --test-dir build -C Release -R '^toxal_quadratic_conductivity_3d$' -V
./build/toxal_quadratic_conductivity_3d 16 centroid
./build/toxal_quadratic_conductivity_3d 16 degree-two
```

On one pinned logical CPU, for 24,576 elements the three full-process
times were 0.628–0.651 s (centroid) versus 0.680–0.702 s (DegreeTwo);
medians 0.629 and 0.695 s. Both modes used 18 iterations and about
10.4 MiB reported peak RSS. Scientific CSV output was byte-identical
over all three same-mode repeats. One matched run at 196,608 elements
took 6.202/6.584 s and 67,204/67,236 KiB, also 18 iterations per mode.
These are accuracy/cost comparisons for one material law on one CPU,
not throughput gains, endurance, or comparisons with commercial solvers.
